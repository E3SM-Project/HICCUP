"""
Direct, concurrent writes into a CDF5 (NETCDF3_64BIT_DATA) file.

The header is written once, here, in one pass, and the file is sized to its
full length without writing data (a sparse file). Going through the netCDF
library instead costs minutes on large grids: every variable or attribute
definition after the first leaves and re-enters define mode, and each time
the library moves the data of every fixed-size variable defined so far.

Workers then write disjoint column ranges of each variable at byte offsets
taken from the header, with os.pwrite. In the classic formats each
variable's data is one contiguous, big-endian block starting at its 'begin'
offset (for record variables with exactly one record, likewise), and the
EAMxx IC variables are laid out (time, ncol, ...), so a column range is one
contiguous byte range; EAM's (time, lev, ncol) gives one range per level.
Workers never touch the header, so no locking or MPI-IO is needed.

The same mechanism sets and reads the restart flags of the chunk_done
variable, so restart state lives in the output file itself. They are 4-byte
ints: EAMxx refuses to open a file with a byte variable in it, read or not.
"""
import os
import struct
from concurrent.futures import ThreadPoolExecutor

import numpy as np

# --------------------------------------------------------------------------------------------------
# Header layout
_TYPE_SIZE = {1: 1, 2: 1, 3: 2, 4: 4, 5: 4, 6: 8, 7: 1, 8: 2, 9: 4, 10: 8, 11: 8}
_TYPE_DTYPE = {1: '>i1', 3: '>i2', 4: '>i4', 5: '>f4', 6: '>f8', 10: '>i8'}
_DTYPE_TYPE = {'i1': 1, 'S1': 2, 'i2': 3, 'i4': 4, 'f4': 5, 'f8': 6, 'i8': 10}
NC_DIMENSION, NC_VARIABLE, NC_ATTRIBUTE = 10, 11, 12
IO_THREADS = 8               # concurrent pwrite/pread calls per task
IO_PIECE = 64 << 20          # bytes per pwrite call


class _Reader:
    def __init__(self, buf):
        self.b, self.o = buf, 0

    def i32(self):
        v = struct.unpack_from('>i', self.b, self.o)[0]; self.o += 4; return v

    def i64(self):
        v = struct.unpack_from('>q', self.b, self.o)[0]; self.o += 8; return v

    def name(self):
        n = self.i64()
        s = self.b[self.o:self.o + n].decode()
        self.o += (n + 3) // 4 * 4
        return s

    def skip_atts(self):
        tag, n = self.i32(), self.i64()
        if tag not in (0, NC_ATTRIBUTE):
            raise ValueError('bad attribute list tag')
        for _ in range(n):
            self.name()
            t, ne = self.i32(), self.i64()
            self.o += (ne * _TYPE_SIZE[t] + 3) // 4 * 4


def read_layout(path, header_bytes=1 << 24):
    """Return (dims {name: length}, numrecs, vars {name: dict(dims, type,
    vsize, begin)}) from a CDF5 header."""
    with open(path, 'rb') as f:
        buf = f.read(header_bytes)
    r = _Reader(buf)
    if buf[:4] != b'CDF\x05':
        raise ValueError(f'{path} is not CDF5')
    r.o = 4
    numrecs = r.i64()
    dims = []
    tag, n = r.i32(), r.i64()
    if tag not in (0, NC_DIMENSION):
        raise ValueError('bad dimension list tag')
    for _ in range(n):
        dims.append((r.name(), r.i64()))
    r.skip_atts()
    tag, n = r.i32(), r.i64()
    if tag not in (0, NC_VARIABLE):
        raise ValueError('bad variable list tag')
    vars_ = {}
    for _ in range(n):
        name = r.name()
        nd = r.i64()
        dimids = [r.i64() for _ in range(nd)]
        r.skip_atts()
        t, vsize, begin = r.i32(), r.i64(), r.i64()
        vars_[name] = dict(dims=[dims[d][0] for d in dimids], type=t,
                           vsize=vsize, begin=begin)
    return dict(dims), numrecs, vars_


# --------------------------------------------------------------------------------------------------
# Header writer
def _pad4(b):
    return b + bytes(-len(b) % 4)


def _name(s):
    b = s.encode()
    return struct.pack('>q', len(b)) + _pad4(b)


def _att_list(atts):
    """Attribute list as the netCDF4 module writes it in CDF5: str as char,
    float as double, int as int64."""
    if not atts:
        return struct.pack('>iq', 0, 0)
    out = [struct.pack('>iq', NC_ATTRIBUTE, len(atts))]
    for k, v in atts.items():
        if isinstance(v, str):
            t, data = 2, v.encode() or b'\x00'    # the library stores '' as one NUL
        elif isinstance(v, (float, np.floating)):
            t, data = 6, np.asarray([v], '>f8').tobytes()
        elif isinstance(v, (int, np.integer)) and not isinstance(v, bool):
            t, data = 10, np.asarray([v], '>i8').tobytes()
        else:
            raise TypeError(f'attribute {k}: unsupported type {type(v)}')
        out.append(_name(k) + struct.pack('>iq', t, len(data) // _TYPE_SIZE[t]) + _pad4(data))
    return b''.join(out)


def create_cdf5(path, dims, variables, gatts=None, numrecs=1):
    """Write a CDF5 header and size the file to hold every variable, without
    writing any data (unwritten regions read as zero). dims: [(name, length)],
    length 0 for the record dimension; variables: [(name, dtype, dims, atts)]
    with dtype one of i1, S1, i2, i4, f4, f8, i8. Fixed-size variables are laid
    out in order after the header, then the record variables. An existing
    file is truncated, keeping its Lustre layout."""
    dimlen = dict(dims)
    dimid = {name: i for i, (name, _) in enumerate(dims)}
    rec = [n for n, length in dims if length == 0]
    vinfo = []
    for name, dt, vdims, atts in variables:
        t = _DTYPE_TYPE[dt]
        size = _TYPE_SIZE[t]
        for d in vdims:
            size *= dimlen[d] if d not in rec else 1
        vinfo.append((name, t, vdims, atts, size + (-size % 4), bool(vdims) and vdims[0] in rec))

    def header(begins):
        out = [b'CDF\x05', struct.pack('>q', numrecs)]
        out.append(struct.pack('>iq', NC_DIMENSION if dims else 0, len(dims)))
        out += [_name(n) + struct.pack('>q', length) for n, length in dims]
        out.append(_att_list(gatts or {}))
        out.append(struct.pack('>iq', NC_VARIABLE if vinfo else 0, len(vinfo)))
        for (name, t, vdims, atts, vsize, _), begin in zip(vinfo, begins):
            out.append(_name(name) + struct.pack('>q', len(vdims))
                       + b''.join(struct.pack('>q', dimid[d]) for d in vdims)
                       + _att_list(atts) + struct.pack('>iqq', t, vsize, begin))
        return b''.join(out)

    # the header length does not depend on the begin values, so lay out once
    off = len(header([0] * len(vinfo)))
    off += -off % 4
    begins = [0] * len(vinfo)
    for k, v in enumerate(vinfo):
        if not v[5]:
            begins[k] = off
            off += v[4]
    recsize = 0
    for k, v in enumerate(vinfo):
        if v[5]:
            begins[k] = off + recsize
            recsize += v[4]
    hdr = header(begins)
    fd = os.open(path, os.O_WRONLY | os.O_CREAT, 0o644)
    try:
        os.ftruncate(fd, 0)
        os.pwrite(fd, hdr, 0)
        os.ftruncate(fd, off + numrecs * recsize)
        os.fsync(fd)
    finally:
        os.close(fd)


# --------------------------------------------------------------------------------------------------
# Writer
class ColumnWriter:
    """Write column ranges of (time, ncol, ...), (ncol, ...) or (time, lev, ncol)
    variables, and
    single elements of 1D flag variables. Large writes are split into pieces
    written by a pool of threads, so a task keeps several requests in flight
    (os.pwrite releases the GIL). Also reads sampled columns back, for the
    check."""

    def __init__(self, path, readonly=False):
        self.dims, self.numrecs, self.vars = read_layout(path)
        self.readonly = readonly
        self.path = path
        self.fd = os.open(path, os.O_RDONLY if readonly else os.O_RDWR)
        self._pool = None

    def _threads(self):
        if self._pool is None:
            self._pool = ThreadPoolExecutor(IO_THREADS, thread_name_prefix='hiccup-io')
        return self._pool

    def _row(self, name):
        """(values per column, numpy dtype, trailing dimension lengths, level
        dimension length) of a column-indexed variable. Two layouts:
        (time,) ncol, ... with each column contiguous (level dimension length
        0), and (time,) lev, ncol (EAM) with one contiguous run of columns per
        level."""
        v = self.vars[name]
        d = [x for x in v['dims'] if x != 'time']
        if len(d) == 2 and d[1] == 'ncol':
            return 1, _TYPE_DTYPE[v['type']], (self.dims[d[0]],), self.dims[d[0]]
        if not d or d[0] != 'ncol':
            raise ValueError(f'{name}: first non-time dimension is not ncol')
        trail = tuple(self.dims[x] for x in d[1:])
        row = 1
        for n in trail:
            row *= n
        return row, _TYPE_DTYPE[v['type']], trail, 0

    def _pwrite(self, buf, off):
        while len(buf):
            k = os.pwrite(self.fd, buf, off)
            buf, off = buf[k:], off + k

    def _write_slice(self, data, dt, off):
        """Encode one slice of columns to big-endian and write it. Each worker
        encodes its own slice, so conversion buffers stay at IO_PIECE per
        thread instead of a copy of the whole chunk."""
        self._pwrite(memoryview(np.ascontiguousarray(data, dtype=dt)).cast('B'), off)

    def write(self, name, col0, data):
        """Write data[ncol_chunk, ...] at column col0 of variable name."""
        self.write_columns({name: data}, col0)

    def write_columns(self, arrays, col0):
        """Write {name: data} at column col0, all variables at once through
        the thread pool, in slices of about IO_PIECE bytes. data is
        [ncol_chunk, ...] in either layout (a (lev, ncol) variable takes
        [ncol_chunk, nlev] and is written one level at a time). Returns once
        every byte is written."""
        jobs = []
        for name, data in arrays.items():
            v = self.vars[name]
            row, dt, trail, nlev = self._row(name)
            size = _TYPE_SIZE[v['type']]
            if nlev:
                if data.shape[1:] != trail:
                    raise ValueError(f'{name}: data shape {data.shape} vs {nlev} levels')
                ncol = self.dims['ncol']
                step = max(1, IO_PIECE // size)
                for k in range(nlev):
                    for j in range(0, data.shape[0], step):
                        jobs.append((data[j:j + step, k], dt,
                                     v['begin'] + (k * ncol + col0 + j) * size))
                continue
            if data.size != data.shape[0] * row:
                raise ValueError(f'{name}: data shape {data.shape} vs row length {row}')
            nb = row * size
            step = max(1, IO_PIECE // nb)
            for k in range(0, data.shape[0], step):
                jobs.append((data[k:k + step], dt, v['begin'] + (col0 + k) * nb))
        if len(jobs) == 1:
            self._write_slice(*jobs[0])
            return
        for f in [self._threads().submit(self._write_slice, *j) for j in jobs]:
            f.result()

    def write_var(self, name, data):
        """Write a whole fixed-size variable, or a record variable of a file
        with one record (both are one contiguous block)."""
        v = self.vars[name]
        if v['type'] == 2:
            raise ValueError(f'{name}: use write_text for char variables')
        buf = np.ascontiguousarray(data, dtype=_TYPE_DTYPE[v['type']]).tobytes()
        if len(buf) > v['vsize']:
            raise ValueError(f'{name}: {len(buf)} bytes do not fit in {v["vsize"]}')
        self._pwrite(memoryview(buf), v['begin'])

    def read_columns(self, name, idx):
        """Columns idx (sorted indices) of a column-indexed variable, read
        through a memory map of the file: [len(idx), ...] in native byte
        order, in either layout. Only the pages holding those columns are
        read."""
        v = self.vars[name]
        _, dt, trail, nlev = self._row(name)
        ncol = self.dims['ncol']
        shape = (nlev, ncol) if nlev else (ncol,) + trail
        m = np.memmap(self.path, dtype=dt, mode='r', offset=v['begin'], shape=shape)
        try:
            if nlev:
                return np.ascontiguousarray(m[:, np.asarray(idx)].T.astype(dt[1:]))
            return m[np.asarray(idx)].astype(dt[1:])
        finally:
            del m

    def drop_cache(self):
        """Flush written data and ask the kernel to drop this file's cached
        pages, so finished chunks do not pile up in the page cache (which
        job accounting may count as the task's memory)."""
        os.fsync(self.fd)
        if hasattr(os, 'posix_fadvise'):
            os.posix_fadvise(self.fd, 0, 0, os.POSIX_FADV_DONTNEED)

    # flag variables: int, or byte in files from HICCUP 2.0.0 (still resumed)
    FLAG_SIZE = {4: 4, 1: 1, 7: 1}

    def _flag_offset(self, name, index):
        """(byte offset, element size) of element index of a 1D flag variable."""
        v = self.vars[name]
        if v['type'] not in self.FLAG_SIZE or len(v['dims']) != 1:
            raise ValueError(f'{name}: flags must be a 1D int or byte variable')
        if not 0 <= index < self.dims[v['dims'][0]]:
            raise IndexError(f'{name}: index {index} out of range')
        size = self.FLAG_SIZE[v['type']]
        return v['begin'] + index * size, size

    def set_flag(self, name, index, value=1):
        """Set one element of a 1D flag variable (one aligned write of 4 bytes,
        big-endian, or 1 byte), after fsync-ing the data written so far, so a
        set flag never stands for data still in a cache."""
        os.fsync(self.fd)
        off, size = self._flag_offset(name, index)
        os.pwrite(self.fd, int(value).to_bytes(size, 'big', signed=True), off)

    def read_flags(self, name):
        """All elements of a 1D flag variable, read from disk (a region never
        written reads as 0)."""
        v = self.vars[name]
        n = self.dims[v['dims'][0]]
        off, size = self._flag_offset(name, 0)
        buf = os.pread(self.fd, n * size, off)
        buf += bytes(n * size - len(buf))
        return [int(x) for x in np.frombuffer(buf, '>i4' if size == 4 else 'i1')]

    def write_text(self, name, text):
        """Overwrite a 1D char variable with text, padded with NUL bytes."""
        v = self.vars[name]
        if v['type'] != 2 or len(v['dims']) != 1:
            raise ValueError(f'{name}: not a 1D char variable')
        n = self.dims[v['dims'][0]]
        b = text.encode()[:n]
        os.pwrite(self.fd, b + bytes(n - len(b)), v['begin'])

    def close(self):
        if self._pool is not None:
            self._pool.shutdown()
            self._pool = None
        if not self.readonly:
            os.fsync(self.fd)
        os.close(self.fd)
