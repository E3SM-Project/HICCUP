"""
Regression and consistency tests of the standardized surface adjustment
(surface-adjust v1). The stored answers pin the method: if a change moves
them, it is a new method version, so bump SURFACE_ADJUST_METHOD and store the
new answers on purpose.
"""
import numpy as np

from hiccup import column, surface
from hiccup.constants import G, GAMMA_STD, RD, T_WARM_CAP, ZVIR

# --------------------------------------------------------------------------------------------------
# Fixed column set
# (source ps [Pa], source surface height [m], model surface height [m], surface T [K]):
#   0 model surface 1 km higher       3 below, Tv_s already above the cap (isothermal)
#   1 model surface 200 m lower       4 same surface
#   2 1.5 km lower, cap engaged       5 400 m higher, cold and high
CASES = [(9.5e4, 500.0, 1500.0, 285.0),
         (9.0e4, 1000.0, 800.0, 280.0),
         (8.0e4, 2000.0, 500.0, 288.0),
         (8.5e4, 1500.0, 1000.0, 296.0),
         (1.0e5, 0.0, 0.0, 300.0),
         (7.0e4, 3000.0, 3400.0, 265.0)]

PS_EXPECTED = np.array([84213.32925118245, 92202.38033310937, 95447.02924937398,
                        90013.19962304679, 100000.00000000001, 66487.04941797124])

# T on target levels -1, -6 and -20 (bottom up)
T_EXPECTED = np.array([[278.22969603429647, 270.4212990160649, 228.88335046724188],
                       [280.9584242301867, 272.7863221509525, 229.38647731065117],
                       [288.45699116665685, 288.03554938625547, 242.19099742367544],
                       [296.0010076888533, 290.2756814629231, 244.50709373987715],
                       [299.6353568662892, 290.6707211090882, 243.06689962837962],
                       [262.15450779314074, 255.60583377029218, 220.340327807126]])


def source_levels(nsrc=60):
    ah = np.concatenate([np.linspace(0, 2e4, nsrc // 2 + 1)[:-1],
                         np.linspace(2e4, 0, nsrc - nsrc // 2 + 1)])
    bh = np.concatenate([np.zeros(nsrc // 2), np.linspace(0, 1, nsrc - nsrc // 2 + 1)])
    return 0.5 * (ah[:-1] + ah[1:]), 0.5 * (bh[:-1] + bh[1:]), ah, bh


def target_levels():
    x = np.linspace(0.0, 1.0, 81)
    eta = np.exp(np.log(1e-4) * (1.0 - x) ** 1.5)
    hybi = np.clip((eta - 0.1) / 0.9, 0.0, 1.0) ** 1.2
    hyai = eta - hybi
    return 0.5 * (hyai[:-1] + hyai[1:]), 0.5 * (hybi[:-1] + hybi[1:]), hyai, hybi


def fixed_columns():
    af, bf, ah, bh = source_levels()
    ps = np.array([c[0] for c in CASES])
    zs = np.array([c[1] for c in CASES]) * G
    zm = np.array([c[2] for c in CASES]) * G
    T = np.empty((len(CASES), af.size))
    q = np.empty_like(T)
    for i, c in enumerate(CASES):
        p = af + bf * ps[i]
        T[i] = np.maximum(c[3] * (p / ps[i]) ** 0.19, 210.0)
        q[i] = 0.012 * (p / ps[i]) ** 3
    return af, bf, ah, bh, ps, zs, zm, T, q


# --------------------------------------------------------------------------------------------------
# Tests
def test_method_name():
    assert surface.SURFACE_ADJUST_METHOD == 'surface-adjust v1'


def test_regression_fixed_columns():
    af, bf, _, _, ps, zs, zm, T, q = fixed_columns()
    hyam, hybm = target_levels()[:2]
    psm, Tm = surface.adjust_columns(af, bf, ps, zs, T, q, zm, hyam, hybm)
    np.testing.assert_allclose(psm, PS_EXPECTED, rtol=1e-12, atol=0)
    np.testing.assert_allclose(Tm[:, [-1, -6, -20]], T_EXPECTED, rtol=1e-12, atol=0)


def test_public_api_matches_pipeline():
    """adjust_columns gives exactly the ps and T that column_kernel writes."""
    af, bf, ah, bh, ps, zs, zm, T, q = fixed_columns()
    hyam, hybm, hyai, hybi = target_levels()
    n, nsrc, nt = ps.size, af.size, hyam.size
    u = np.full((n, nsrc), 5.0)
    trc = np.full((1, n, nsrc), 1e-6)
    To, qo, uo, vo = (np.empty((n, nt)) for _ in range(4))
    tro, pso, diag = np.empty((1, n, nt)), np.empty(n), np.empty((n, 3))
    column.column_kernel(True, af, bf, ah, bh, ps, zs, zm, T, q, u, u, trc,
                         hyam, hybm, hyai, hybi, 1e5, 15000.0, To, qo, uo, vo, tro, pso, diag)
    psm, Tm = surface.adjust_columns(af, bf, ps, zs, T, q, zm, hyam, hybm)
    assert np.array_equal(psm, pso) and np.array_equal(Tm, To)
    assert surface.adjust_columns(af, bf, ps, zs, T, q, zm).shape == ps.shape
    ps1, T1 = surface.adjust_column(af, bf, ps[2], zs[2], T[2], q[2], zm[2], hyam, hybm)
    assert ps1 == psm[2] and np.array_equal(T1, Tm[2])


def test_same_surface_keeps_ps():
    af, bf, _, _, ps, zs, _, T, q = fixed_columns()
    psm = surface.adjust_columns(af, bf, ps, zs, T, q, zs)
    np.testing.assert_allclose(psm, ps, rtol=1e-14)


def test_downward_closed_form():
    """Below the source surface ps follows the closed form with the capped
    lapse rate, from the source surface virtual temperature."""
    af, bf, _, _, ps, zs, zm, T, q = fixed_columns()
    psm = surface.adjust_columns(af, bf, ps, zs, T, q, zm)
    for i in (1, 2, 3):
        p = af + bf * ps[i]
        k = np.where(p < ps[i])[0][-1]
        Tv_s = T[i, k] * (1 + ZVIR * q[i, k]) * (ps[i] / p[k]) ** (RD * GAMMA_STD / G)
        dz = (zs[i] - zm[i]) / G
        gam = GAMMA_STD
        if Tv_s + gam * dz > T_WARM_CAP:
            gam = (T_WARM_CAP - Tv_s) / dz if Tv_s <= T_WARM_CAP else 0.0
        if gam > 0:
            expect = ps[i] * (1 + gam * dz / Tv_s) ** (G / (RD * gam))
        else:
            expect = ps[i] * np.exp(G * dz / (RD * Tv_s))
        assert abs(psm[i] - expect) < 1e-8 * expect, (i, psm[i], expect)
    assert CASES[3][3] > T_WARM_CAP   # case 3 exercises the isothermal branch


def test_pressure_level_source():
    """Pressure-level sources: a_full = levels, b_full = 0. Levels at or
    below the source surface are ignored, so their values do not matter."""
    plev = np.array([5e3, 1e4, 2e4, 3e4, 5e4, 7e4, 8.5e4, 9.25e4, 1e5])
    T = 288.0 * (plev / 1e5) ** 0.19
    q = 0.01 * (plev / 1e5) ** 3
    zs, zm, ps = 800 * G, 1300 * G, 9.2e4
    ps1 = surface.adjust_column(plev, 0 * plev, ps, zs, T, q, zm)
    T2 = T.copy()
    T2[-1] = 400.0                     # 1000 hPa is underground here
    ps2 = surface.adjust_column(plev, 0 * plev, ps, zs, T2, q, zm)
    assert ps1 == ps2 and 8.5e4 < ps1 < 8.8e4
