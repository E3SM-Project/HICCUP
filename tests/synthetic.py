"""
Small synthetic ERA5 model-level inputs for end-to-end tests, written with
the names and layout of scripts/grib_to_nc.sh output.
"""
import os

import netCDF4 as nc
import numpy as np

G = 9.80616


def hybrid_levels(nlev):
    """Half-level a [Pa] and b, top to bottom: pure pressure above 200 hPa."""
    eta = np.linspace(0.0, 1.0, nlev + 1) ** 1.5
    b = np.clip((eta - 0.2) / 0.8, 0.0, 1.0) ** 1.3
    a = (eta - b) * 1.0e5
    a[0] = 0.0
    return a, b


def make_era5_ml(src_dir, date='2011-05-19', hour=18, nlev=30, dlat=2.0, seed=0):
    """Write ERA5.ml.<date>.<hh>.{3d.nc,sfc.nc,ab.txt} into src_dir and
    return the file stem. Fields vary smoothly with latitude, longitude and
    pressure, with some seeded noise, and the surface has mountains."""
    os.makedirs(src_dir, exist_ok=True)
    stem = os.path.join(src_dir, f'ERA5.ml.{date}.{hour:02d}')
    rng = np.random.default_rng(seed)
    lat = 90.0 - dlat * np.arange(int(round(180 / dlat)) + 1)
    lon = dlat * np.arange(int(round(360 / dlat)))
    la, lo = np.meshgrid(np.deg2rad(lat), np.deg2rad(lon), indexing='ij')
    ah, bh = hybrid_levels(nlev)
    af, bf = 0.5 * (ah[:-1] + ah[1:]), 0.5 * (bh[:-1] + bh[1:])

    zs = G * np.clip(3000.0 * np.exp(-((la - 0.6) ** 2 + (lo - 1.5) ** 2) / 0.05)
                     + 1500.0 * np.sin(3 * lo) ** 2 * np.cos(la) ** 4, 0.0, None)
    ps = 1.01e5 * np.exp(-zs / (287.0 * 270.0)) * (1 + 0.01 * np.sin(2 * lo) * np.cos(la))
    p = af[:, None, None] + bf[:, None, None] * ps[None]
    sig = p / ps[None]
    noise = lambda s: s * rng.standard_normal(p.shape)
    t = 300.0 - 40.0 * np.sin(la) ** 2 - 60.0 * (1 - sig ** 0.3) + noise(0.5)
    t = np.maximum(t, 190.0)
    q = 0.018 * np.cos(la) ** 2 * sig ** 3 * (1 + noise(0.05))
    q = np.clip(q, 1e-7, None)
    u = 25.0 * np.cos(la) * (1 - sig) + 5.0 * np.sin(2 * lo) + noise(0.5)
    v = 5.0 * np.sin(la) * np.cos(lo) + noise(0.5)
    clwc = np.clip(1e-4 * np.cos(3 * lo) * sig ** 2 + noise(2e-5), 0.0, None)
    ciwc = np.clip(5e-5 * np.sin(2 * la) ** 2 * (1 - sig) + noise(1e-5), 0.0, None)
    cswc = np.clip(2e-5 * np.cos(la) * sig + noise(5e-6), 0.0, None)
    o3 = 1e-7 + 8e-6 * np.exp(-((np.log(p) - np.log(1e3)) ** 2) / 2.0)

    with nc.Dataset(stem + '.3d.nc', 'w', format='NETCDF4') as d:
        d.createDimension('time', 1)
        d.createDimension('level', nlev)
        d.createDimension('latitude', lat.size)
        d.createDimension('longitude', lon.size)
        tv = d.createVariable('time', 'i4', ('time',))
        tv.units = f'hours since {date} 00:00:00.0'
        tv[:] = hour
        d.createVariable('level', 'i4', ('level',))[:] = np.arange(1, nlev + 1)
        d.createVariable('latitude', 'f4', ('latitude',))[:] = lat
        d.createVariable('longitude', 'f4', ('longitude',))[:] = lon
        for name, f in [('t', t), ('q', q), ('u', u), ('v', v), ('clwc', clwc), ('ciwc', ciwc),
                        ('cswc', cswc), ('o3', o3)]:
            d.createVariable(name, 'f4', ('time', 'level', 'latitude', 'longitude'))[0] = f

    with nc.Dataset(stem + '.sfc.nc', 'w', format='NETCDF4') as d:
        d.createDimension('time', 1)
        d.createDimension('level', 1)
        d.createDimension('latitude', lat.size)
        d.createDimension('longitude', lon.size)
        tv = d.createVariable('time', 'i4', ('time',))
        tv.units = f'hours since {date} 00:00:00.0'
        tv[:] = hour
        d.createVariable('level', 'i4', ('level',))[:] = [1]
        d.createVariable('latitude', 'f4', ('latitude',))[:] = lat
        d.createVariable('longitude', 'f4', ('longitude',))[:] = lon
        d.createVariable('lnsp', 'f4', ('time', 'level', 'latitude', 'longitude'))[0, 0] = np.log(ps)
        d.createVariable('z', 'f4', ('time', 'level', 'latitude', 'longitude'))[0, 0] = zs

    np.savetxt(stem + '.ab.txt', np.column_stack([ah, bh]), fmt='%.15g')
    return stem
