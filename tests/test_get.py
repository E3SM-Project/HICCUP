"""
hiccup get, without the network: CDS requests and their bookkeeping through a
stand-in client, the hybrid coefficient file, and the OISST download.
"""
import io
import json
import os

import numpy as np

from hiccup import get


# --------------------------------------------------------------------------------------------------
# Stand-ins
class FakeRemote:
    def __init__(self, rid, status):
        self.request_id, self.status = rid, status

    def download(self, path):
        with open(path, 'w') as f:
            f.write(self.request_id)


class FakeClient:
    def __init__(self):
        self.submitted = []
        self.status = {}

    def submit(self, collection, req):
        assert collection == 'reanalysis-era5-complete'
        self.submitted.append(req)
        return FakeRemote(f'id{len(self.submitted)}', 'accepted')

    def get_remote(self, rid):
        return FakeRemote(rid, self.status.get(rid, 'running'))


# --------------------------------------------------------------------------------------------------
# Tests
def test_era5_ml_submit_status_download(tmp_path):
    d, c, logs = str(tmp_path), FakeClient(), []
    assert get.era5_ml('status', d, client=c, log=logs.append) == 1
    assert get.era5_ml('submit', d, '2011-05-19', 18, client=c, log=logs.append) == 0
    reqs = {r['levelist']: r for r in c.submitted}
    assert reqs['1/to/137']['param'] == '75/76/130/131/132/133/203/246/247'
    assert reqs['1']['param'] == '129/152' and reqs['1']['time'] == '18:00:00'
    with open(os.path.join(d, 'cds_requests.json')) as f:
        ids = json.load(f)
    assert sorted(ids) == ['ERA5.ml.2011-05-19.18.3d.grib', 'ERA5.ml.2011-05-19.18.sfc.grib']

    get.era5_ml('submit', d, '2011-05-19', 18, client=c, log=logs.append)
    assert len(c.submitted) == 2                       # not submitted twice

    c.status[ids['ERA5.ml.2011-05-19.18.3d.grib']] = 'successful'
    get.era5_ml('download', d, client=c, log=logs.append)
    assert os.path.exists(os.path.join(d, 'ERA5.ml.2011-05-19.18.3d.grib'))
    assert not os.path.exists(os.path.join(d, 'ERA5.ml.2011-05-19.18.sfc.grib'))


def test_write_ab(tmp_path):
    pv = [0.0, 2000.0, 0.0, 0.0, 0.5, 1.0]
    path = str(tmp_path / 'ab.txt')
    get.write_ab(pv, path)
    np.testing.assert_array_equal(np.loadtxt(path), [[0, 0], [2000, 0.5], [0, 1]])


def test_noaa_oisst(tmp_path):
    urls = []

    def opener(url):
        urls.append(url)
        return io.BytesIO(b'netcdf bytes')

    paths = get.noaa_oisst(str(tmp_path), 2011, log=lambda s: None, opener=opener)
    assert [os.path.basename(p) for p in paths] == ['sst.day.mean.2011.nc', 'icec.day.mean.2011.nc']
    assert urls[0] == f'{get.OISST_URL}/sst.day.mean.2011.nc'
    get.noaa_oisst(str(tmp_path), 2011, log=lambda s: None, opener=opener)
    assert len(urls) == 2                              # existing files are kept
