"""
End-to-end tests of hiccup ic: one call creates, fills and checks the file;
restart flags live in the file; several tasks give the same file as one.
"""
import json
import os
import shutil
import subprocess
import sys

import netCDF4 as nc
import numpy as np
import pytest

from hiccup import __version__, sources
from hiccup.check import run_check
from hiccup.cli import main
from hiccup.constants import G
from hiccup.ic import make_config, make_ic
from hiccup.sources import common
from hiccup.writer import ColumnWriter

from synthetic import make_era5_ml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VERT = os.path.join(ROOT, 'files_vert', 'L80_for_E3SMv3.nc')
TEST_DATA = os.path.join(ROOT, 'test_data')
DATE, HOUR = '2011-05-19', 18
FIELDS = ['T_mid', 'U', 'V', 'qv', 'qc', 'qi', 'o3_volume_mix_ratio', 'ps', 'phis']
# the types EAMxx's scorpio interface accepts; it refuses to open a file that
# holds a variable of any other type, whether or not it reads it
EAMXX_TYPES = {np.dtype('i4'), np.dtype('i8'), np.dtype('f4'), np.dtype('f8'), np.dtype('S1')}


def unreadable_by_eamxx(path):
    """Variables of path whose type EAMxx cannot open (empty if none)."""
    with nc.Dataset(path) as o:
        return [k for k, v in o.variables.items() if v.dtype not in EAMXX_TYPES]


# --------------------------------------------------------------------------------------------------
# Fixtures
def make_topo(path, ncol=3000, seed=1):
    """Random target columns with a smooth surface, as a topography file."""
    rng = np.random.default_rng(seed)
    lat = np.rad2deg(np.arcsin(rng.uniform(-1, 1, ncol)))
    lon = rng.uniform(0, 360, ncol)
    phis = G * np.clip(2500 * np.exp(-((lat - 35) ** 2 + (lon - 85) ** 2) / 80.0)
                             + 800 * np.sin(np.deg2rad(3 * lon)) ** 2, 0, None)
    with nc.Dataset(path, 'w') as t:
        t.createDimension('ncol_d', ncol)
        for name, x in [('lat_d', lat), ('lon_d', lon), ('PHIS_d', phis)]:
            t.createVariable(name, 'f8', ('ncol_d',))[:] = x
    return path


@pytest.fixture(scope='module')
def inputs(tmp_path_factory):
    d = tmp_path_factory.mktemp('inputs')
    make_era5_ml(str(d / 'src'), DATE, HOUR, nlev=20, dlat=4.0)
    return dict(src_dir=str(d / 'src'), topo=make_topo(str(d / 'topo.nc')))


def config(inputs, **kw):
    f = sources.find_files('era5-ml', inputs['src_dir'], DATE, HOUR)
    args = dict(source='era5-ml', atm=f['atm'], sfc=f['sfc'], ab=f['ab'], topo=inputs['topo'],
                vert=VERT, date=DATE, hour=HOUR, chunk=700)
    args.update(kw)
    return make_config(**args)


def read(path, names=FIELDS):
    with nc.Dataset(path) as o:
        return {k: np.array(o[k][:]) for k in names}


def quiet(s):
    pass


# --------------------------------------------------------------------------------------------------
# Tests
def test_find_files(inputs):
    f = sources.find_files('era5-ml', inputs['src_dir'], DATE, HOUR)
    assert f['atm'].endswith('ERA5.ml.2011-05-19.18.3d.nc') and f['ab'].endswith('.ab.txt')
    assert f['ref'] is None
    assert sources.find_files('era5-ml', inputs['src_dir'], DATE, 0)['atm'] is None


def test_one_call_creates_fills_checks(inputs, tmp_path):
    out = str(tmp_path / 'ic.nc')
    assert make_ic(out, config(inputs), task=0, ntasks=1, log=quiet) == 0
    assert not os.path.exists(out + '.partial')
    assert unreadable_by_eamxx(out) == []
    with nc.Dataset(out) as o:
        assert o.data_model == 'NETCDF3_64BIT_DATA'
        assert o.hiccup_version == __version__
        assert o.surface_adjust_method == 'surface-adjust v2'
        assert o.horizontal_interpolation == 'bicubic' and o.wind_tf_depth == 15000.0
        assert json.loads(o.hiccup_config)['source'] == 'era5-ml'
        assert np.all(o['chunk_done'][:] == 1) and o['chunk_done'].size == 5
        assert nc.chartostring(o['check_status'][:]) == 'passed'
        assert 'CHECK PASSED' in str(nc.chartostring(o['check_report'][:]))
        assert np.all(np.isfinite(o['T_mid'][:])) and o['T_mid'].shape == (1, 3000, 80)
        with nc.Dataset(inputs['topo']) as t:
            assert np.array_equal(o['phis'][0], t['PHIS_d'][:])


def test_restart_redoes_only_missing_chunks(inputs, tmp_path):
    out = str(tmp_path / 'ic.nc')
    cfg = config(inputs)
    make_ic(out, cfg, task=0, ntasks=1, log=quiet)
    ref = read(out)
    # simulate a crash in chunk 2: flag cleared, its data garbage
    w = ColumnWriter(out)
    w.write('T_mid', 1400, np.full((700, 80), -1.0))
    w.write('ps', 1400, np.zeros(700))
    flags = w.read_flags('chunk_done')
    w.close()
    with nc.Dataset(out, 'r+') as o:
        o['chunk_done'][2] = 0
    logs = []
    assert make_ic(out, cfg, task=0, ntasks=1, log=logs.append) == 0
    assert flags == [1] * 5
    assert any('5 chunks, 1 to do' in s for s in logs)
    new = read(out)
    assert all(np.array_equal(ref[k], new[k]) for k in FIELDS)
    # nothing left: a third call only checks
    logs = []
    assert make_ic(out, cfg, task=0, ntasks=1, log=logs.append) == 0
    assert any('0 to do' in s for s in logs) and not any('source loaded' in s for s in logs)


def test_rerun_with_other_settings_refused(inputs, tmp_path):
    out = str(tmp_path / 'ic.nc')
    make_ic(out, config(inputs), task=0, ntasks=1, check=False, log=quiet)
    with pytest.raises(ValueError, match='horiz'):
        make_ic(out, config(inputs, horiz='bilinear'), task=0, ntasks=1, log=quiet)
    assert make_ic(out, config(inputs, horiz='bilinear'), task=0, ntasks=1, force=True,
                   log=quiet) == 0
    with nc.Dataset(out) as o:
        assert o.horizontal_interpolation == 'bilinear'


def test_two_tasks_match_one(inputs, tmp_path):
    one = str(tmp_path / 'one.nc')
    make_ic(one, config(inputs), task=0, ntasks=1, log=quiet)
    two = str(tmp_path / 'two.nc')
    cmd = [sys.executable, '-m', 'hiccup', 'ic', '--out', two, '--source', 'era5-ml',
           '--src-dir', inputs['src_dir'], '--topo', inputs['topo'], '--vert', VERT,
           '--date', DATE, '--hour', str(HOUR), '--chunk', '700', '--ntasks', '2']
    env = {k: v for k, v in os.environ.items() if not k.startswith('SLURM_')}
    # task 1 starts first, so it has to wait for task 0 to create the file
    p1 = subprocess.Popen(cmd + ['--task', '1'], env=env, stdout=subprocess.PIPE, text=True)
    p0 = subprocess.Popen(cmd + ['--task', '0'], env=env, stdout=subprocess.PIPE, text=True)
    out0, out1 = p0.communicate(timeout=600)[0], p1.communicate(timeout=600)[0]
    assert p0.returncode == 0 and p1.returncode == 0, out0 + out1
    assert 'task 1/2: 5 chunks' not in out1 and 'task 1/2: 2 chunks, 2 to do' in out1
    assert 'CHECK PASSED' in out0 and 'CHECK' not in out1
    a, b = read(one), read(two)
    assert all(np.array_equal(a[k], b[k]) for k in FIELDS)


def test_cli_check(inputs, tmp_path):
    out = str(tmp_path / 'ic.nc')
    make_ic(out, config(inputs), task=0, ntasks=1, check=False, log=quiet)
    with nc.Dataset(out) as o:
        assert nc.chartostring(o['check_status'][:]) == 'pending'
    with pytest.raises(SystemExit) as e:
        main(['check', '--out', out, '--nsample', '500'])
    assert e.value.code == 0
    with nc.Dataset(out) as o:
        assert nc.chartostring(o['check_status'][:]) == 'passed'


def test_era5_pressure_levels_with_z500(tmp_path):
    """Real ERA5 pressure-level test data on ne30, with the hydrostatic check."""
    atm = os.path.join(TEST_DATA, 'HICCUP_TEST.ERA5.atm.low-res.nc')
    sfc = os.path.join(TEST_DATA, 'HICCUP_TEST.ERA5.sfc.low-res.nc')
    topo = os.path.join(TEST_DATA, 'USGS-topo_ne30-np4_smoothedx6t_20260403.nc')
    out = str(tmp_path / 'ic.nc')
    cfg = make_config(source='era5-pl', atm=atm, sfc=sfc, topo=topo, vert=VERT,
                      date='2008-10-01', hour=0, ref=atm)
    lines = []
    assert make_ic(out, cfg, task=0, ntasks=1, log=lines.append) == 0
    z = [s for s in lines if 'z500' in s][0]
    assert 'columns with ps > 700 hPa' in z


def test_wrong_time_refused(inputs, tmp_path):
    """Single-record files must hold the requested date and hour."""
    for kw in (dict(hour=0), dict(date='2011-05-20')):
        cfg = config(inputs, **kw)
        with pytest.raises(ValueError, match='not found'):
            make_ic(str(tmp_path / 'ic.nc'), cfg, task=0, ntasks=1, force=True, log=quiet)


def test_float32_tenth_degree_grid():
    """0.1 degree coordinates stored as float32 are accepted and regularized."""
    lat = (90.0 - 0.1 * np.arange(1801)).astype(np.float32)
    lon = (0.1 * np.arange(3600)).astype(np.float32)
    assert not np.allclose(np.diff(lat), np.diff(lat)[0])   # what tripped the old check
    la, lo = common.check_grid(lat, lon)
    assert la.dtype == np.float64 and la[-1] == -90.0
    assert np.abs(np.diff(la) + 0.1).max() < 1e-12 and np.abs(np.diff(lo) - 0.1).max() < 1e-12
    with pytest.raises(ValueError):
        common.check_grid(lat[:-3], lon)


def test_check_catches_bad_ps_and_empty_z500_sample(tmp_path):
    atm = os.path.join(TEST_DATA, 'HICCUP_TEST.ERA5.atm.low-res.nc')
    sfc = os.path.join(TEST_DATA, 'HICCUP_TEST.ERA5.sfc.low-res.nc')
    topo = os.path.join(TEST_DATA, 'USGS-topo_ne30-np4_smoothedx6t_20260403.nc')
    out = str(tmp_path / 'ic.nc')
    cfg = make_config(source='era5-pl', atm=atm, sfc=sfc, topo=topo, vert=VERT,
                      date='2008-10-01', hour=0, ref=atm)
    make_ic(out, cfg, task=0, ntasks=1, check=False, log=quiet)
    with nc.Dataset(out) as o:
        ncol = len(o.dimensions['ncol'])
    # the one sampled column put on high ground: none passes the ps > 700 hPa cut
    col = np.random.default_rng(0).choice(ncol, 1, replace=False)[0]
    w = ColumnWriter(out)
    w.write('ps', col, np.array([6.0e4]))
    w.close()
    ok, lines = run_check(out, nsample=1, ref_pl=atm)
    assert any('z500: skipped' in s for s in lines)
    w = ColumnWriter(out)
    w.write('ps', 0, np.zeros(10))
    w.close()
    ok, lines = run_check(out, nsample=ncol, ref_pl=atm)
    assert not ok and any('nonpositive ps' in s for s in lines)


def test_output_that_is_an_input_refused(inputs, tmp_path):
    """--force must never delete an input given as the output path."""
    cfg = config(inputs)
    for k in ('atm', 'topo'):
        with pytest.raises(ValueError, match=f'--{k}'):
            make_ic(cfg[k], cfg, task=0, ntasks=1, force=True, log=quiet)
        assert os.path.exists(cfg[k])
    # nor an input named like the .partial file made next to the output
    sfc = str(tmp_path / 'ic.nc.partial')
    shutil.copy(cfg['sfc'], sfc)
    with pytest.raises(ValueError, match='--sfc'):
        make_ic(str(tmp_path / 'ic.nc'), config(inputs, sfc=sfc), task=0, ntasks=1, log=quiet)
    assert os.path.exists(sfc)


def test_surface_file_on_another_grid_refused(inputs, tmp_path):
    """A surface file with the latitudes flipped would line up wrongly."""
    cfg = config(inputs)
    sfc = str(tmp_path / 'sfc_flipped.nc')
    with nc.Dataset(cfg['sfc']) as a, nc.Dataset(sfc, 'w') as b:
        for d in a.dimensions.values():
            b.createDimension(d.name, None if d.isunlimited() else len(d))
        for name, v in a.variables.items():
            w = b.createVariable(name, v.dtype, v.dimensions)
            w.setncatts({k: v.getncattr(k) for k in v.ncattrs()})
            w[:] = v[::-1] if name == 'latitude' else v[:]
    with pytest.raises(ValueError, match='not on the grid'):
        make_ic(str(tmp_path / 'ic.nc'), config(inputs, sfc=sfc), task=0, ntasks=1, log=quiet)


def test_reference_given_on_resume_is_used(tmp_path):
    """A --ref-pl given when resuming wins over the stored (empty) one."""
    atm = os.path.join(TEST_DATA, 'HICCUP_TEST.ERA5.atm.low-res.nc')
    sfc = os.path.join(TEST_DATA, 'HICCUP_TEST.ERA5.sfc.low-res.nc')
    topo = os.path.join(TEST_DATA, 'USGS-topo_ne30-np4_smoothedx6t_20260403.nc')
    out = str(tmp_path / 'ic.nc')
    kw = dict(source='era5-pl', atm=atm, sfc=sfc, topo=topo, vert=VERT, date='2008-10-01', hour=0)
    make_ic(out, make_config(**kw), task=0, ntasks=1, check=False, log=quiet)
    lines = []
    assert make_ic(out, make_config(ref=atm, **kw), task=0, ntasks=1, log=lines.append) == 0
    assert any('z500 (recomputed' in s for s in lines)


def test_check_fails_without_finite_z500_reference(tmp_path):
    atm = os.path.join(TEST_DATA, 'HICCUP_TEST.ERA5.atm.low-res.nc')
    sfc = os.path.join(TEST_DATA, 'HICCUP_TEST.ERA5.sfc.low-res.nc')
    topo = os.path.join(TEST_DATA, 'USGS-topo_ne30-np4_smoothedx6t_20260403.nc')
    out = str(tmp_path / 'ic.nc')
    cfg = make_config(source='era5-pl', atm=atm, sfc=sfc, topo=topo, vert=VERT,
                      date='2008-10-01', hour=0)
    make_ic(out, cfg, task=0, ntasks=1, check=False, log=quiet)
    ref = str(tmp_path / 'ref.nc')
    with nc.Dataset(atm) as a, nc.Dataset(ref, 'w') as b:
        for d in a.dimensions.values():
            b.createDimension(d.name, None if d.isunlimited() else len(d))
        for name in ('pressure_level', 'latitude', 'longitude', 'valid_time', 'z'):
            if name not in a.variables:
                continue
            v = a[name]
            w = b.createVariable(name, v.dtype, v.dimensions)
            w.setncatts({k: v.getncattr(k) for k in v.ncattrs() if k != '_FillValue'})
            w[:] = np.full(v.shape, np.nan) if name == 'z' else v[:]
    ok, lines = run_check(out, nsample=200, ref_pl=ref)
    assert not ok and any('no finite reference' in s for s in lines)


def test_masked_topography_refused(inputs, tmp_path):
    """A missing PHIS_d value is refused, not taken as its fill value."""
    topo = str(tmp_path / 'topo_masked.nc')
    shutil.copy(inputs['topo'], topo)
    with nc.Dataset(topo, 'a') as t:
        t['PHIS_d'][5] = np.ma.masked
    with pytest.raises(ValueError, match='non-finite topography'):
        make_ic(str(tmp_path / 'ic.nc'), config(inputs, topo=topo), task=0, ntasks=1, log=quiet)


def test_vertical_file_without_lev():
    """lev and ilev follow from the coefficients when the file lacks them."""
    from hiccup.pipeline import load_vert
    vert = load_vert(os.path.join(ROOT, 'files_vert', 'vert_coord_E3SM_L72.nc'))
    np.testing.assert_allclose(vert['lev'], 1000.0 * (vert['hyam'] + vert['hybm']))
    assert vert['ilev'].size == vert['lev'].size + 1


def test_waiting_task_rides_out_a_replaced_file(inputs, tmp_path, monkeypatch):
    """A task polling for the output keeps waiting if the file vanishes
    between polls (task 0 replacing it under --force)."""
    from hiccup import ic as icmod
    out = str(tmp_path / 'ic.nc')
    cfg = config(inputs)
    make_ic(out, cfg, task=0, ntasks=1, check=False, log=quiet)
    real, calls = icmod.read_config, []

    def flaky(path):
        calls.append(path)
        if len(calls) == 1:
            raise FileNotFoundError(path)
        return real(path)

    monkeypatch.setattr(icmod, 'read_config', flaky)
    monkeypatch.setattr(icmod, 'POLL', 0.01)
    stored = icmod.prepare(out, cfg, 1, 2, False, '', 10.0, quiet)
    assert len(calls) == 2 and stored['horiz'] == cfg['horiz']


def test_slurm_task(monkeypatch):
    from hiccup.ic import slurm_task
    for k in ('SLURM_PROCID', 'SLURM_NTASKS', 'SLURM_STEP_NUM_TASKS', 'SLURM_JOB_ID',
              'SLURM_STEP_ID'):
        monkeypatch.delenv(k, raising=False)
    # a batch script outside srun: the allocation's task count is not ours
    monkeypatch.setenv('SLURM_NTASKS', '8')
    monkeypatch.setenv('SLURM_JOB_ID', '42')
    assert slurm_task() == (0, 1, '')
    monkeypatch.setenv('SLURM_PROCID', '3')
    monkeypatch.setenv('SLURM_STEP_NUM_TASKS', '4')
    monkeypatch.setenv('SLURM_STEP_ID', '0')
    assert slurm_task() == (3, 4, '42.0')
    monkeypatch.setenv('SLURM_PROCID', '4')
    with pytest.raises(ValueError, match='outside'):
        slurm_task()


def test_check_records_failure_for_zero_temperature(tmp_path):
    """T = 0 fails the check (and is recorded), not a crash in qsat."""
    from hiccup.ic import check_and_record
    atm = os.path.join(TEST_DATA, 'HICCUP_TEST.ERA5.atm.low-res.nc')
    sfc = os.path.join(TEST_DATA, 'HICCUP_TEST.ERA5.sfc.low-res.nc')
    topo = os.path.join(TEST_DATA, 'USGS-topo_ne30-np4_smoothedx6t_20260403.nc')
    out = str(tmp_path / 'ic.nc')
    cfg = make_config(source='era5-pl', atm=atm, sfc=sfc, topo=topo, vert=VERT,
                      date='2008-10-01', hour=0)
    make_ic(out, cfg, task=0, ntasks=1, check=False, log=quiet)
    with nc.Dataset(out) as o:
        ncol, nlev = len(o.dimensions['ncol']), len(o.dimensions['lev'])
    w = ColumnWriter(out)
    w.write('T_mid', 0, np.zeros((10, nlev)))
    w.close()
    ok, lines = check_and_record(out, nsample=ncol, log=quiet)
    assert not ok and any('nonpositive T_mid' in s for s in lines)
    with nc.Dataset(out) as o:
        assert nc.chartostring(o['check_status'][:]) == 'failed'
