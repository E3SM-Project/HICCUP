"""
Output conventions of each target model: variable names, units, attributes
and unit conversions. The pipeline works with generic names; a Target maps
them onto the file.

Generic fields from hiccup.pipeline.process_chunk:
  t [K], u, v [m/s], qv, qc, qi [kg/kg], o3 [kg/kg, mass mixing ratio],
  ps [Pa] on the model surface, phis [m2/s2] (PHIS_d of the topography file)
"""
from dataclasses import dataclass, field

from hiccup.constants import MWDRY, MWO3

TARGETS = ['eamxx']


@dataclass
class Target:
    """One target model's IC layout. Fields are (time, ncol, lev) float32;
    ps and phis are (time, ncol) float64."""
    name: str
    title: str
    names: dict                       # generic name -> file name
    meta: dict                        # file name -> (units, long_name)
    scale: dict = field(default_factory=dict)   # generic name -> factor applied before writing

    def fields_3d(self):
        return [self.names[k] for k in ('t', 'u', 'v', 'qv', 'qc', 'qi', 'o3')]

    def to_file(self, out):
        """Generic pipeline output -> {file name: array}, with unit conversions."""
        res = {}
        for k, a in out.items():
            if k in self.scale:
                a = a * self.scale[k]
            res[self.names[k]] = a
        return res


# --------------------------------------------------------------------------------------------------
# EAMxx
def eamxx(snow_to_ice=True):
    return Target(
        name='eamxx',
        title='EAMxx initial condition from reanalysis',
        names={'t': 'T_mid', 'u': 'U', 'v': 'V', 'qv': 'qv', 'qc': 'qc', 'qi': 'qi',
               'o3': 'o3_volume_mix_ratio', 'ps': 'ps', 'phis': 'phis'},
        meta={
            'T_mid': ('K', 'temperature'),
            'U': ('m/s', 'zonal wind'),
            'V': ('m/s', 'meridional wind'),
            'qv': ('kg/kg', 'water vapor wet mixing ratio (specific humidity)'),
            'qc': ('kg/kg', 'cloud liquid wet mixing ratio'),
            'qi': ('kg/kg', 'cloud ice wet mixing ratio'
                   + (' (ice + snow where available)' if snow_to_ice else '')),
            'o3_volume_mix_ratio': ('mol/mol', 'ozone volume mixing ratio'),
            'ps': ('Pa', 'surface pressure (on PHIS_d)'),
            'phis': ('m2/s2', 'surface geopotential (PHIS_d of the topography file)'),
        },
        scale={'o3': MWDRY / MWO3},   # mass -> volume mixing ratio
    )


def get_target(name, snow_to_ice=True):
    if name == 'eamxx':
        return eamxx(snow_to_ice)
    raise ValueError(f'unknown target {name}')
