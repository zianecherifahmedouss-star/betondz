"""Valeurs attendues calculées à la main ou par équilibre de la section."""

import pytest

from betondz import (Materiaux, combinaison_elu, effort_tranchant, flexion_simple,
                     poteau_as_limites, poteau_nu_max)


def test_materiaux():
    m = Materiaux(25, 400)
    assert m.ft28 == pytest.approx(2.1)
    assert m.fbu == pytest.approx(14.167, abs=1e-3)
    assert m.fsu == pytest.approx(347.83, abs=1e-2)


def test_combinaison():
    assert combinaison_elu(100, 50) == pytest.approx(210)


def test_flexion_sans_aciers_comprimes():
    r = flexion_simple(150, 0.30, 0.45)
    assert r.mu == pytest.approx(0.1743, abs=1e-4)
    assert r.mu_limite == pytest.approx(0.392, abs=1e-3)
    assert r.as_tendu == pytest.approx(10.61, abs=0.01)
    assert r.as_comprime == 0


def test_flexion_avec_aciers_comprimes_equilibre():
    b, d, dp, mat = 0.30, 0.45, 0.05, Materiaux()
    r = flexion_simple(400, b, d, mat, dp)
    assert r.as_comprime > 0
    beton = 0.8 * r.alpha * b * d * mat.fbu
    sc = min(200000 * 0.0035 * (1 - dp / (r.alpha * d)), mat.fsu)
    acier_c = r.as_comprime * 1e-4 * sc
    assert beton + acier_c == pytest.approx(r.as_tendu * 1e-4 * mat.fsu)
    assert beton * r.z + acier_c * (d - dp) == pytest.approx(0.400)


def test_non_fragilite():
    r = flexion_simple(5, 0.30, 0.45)
    assert r.as_min == pytest.approx(1.63, abs=0.01)
    assert r.as_retenu == r.as_min


def test_effort_tranchant():
    r = effort_tranchant(150, 0.30, 0.45)
    assert r.tau_u == pytest.approx(1.111, abs=1e-3)
    assert r.beton_verifie
    assert r.at_sur_st == pytest.approx(7.85, abs=0.01)
    assert not effort_tranchant(600, 0.30, 0.45).beton_verifie


def test_poteau():
    assert poteau_nu_max(0.30, 0.30, 2.10, 12.06) == pytest.approx(1451.3, abs=0.5)
    assert poteau_as_limites(0.30, 0.30) == pytest.approx((4.8, 45))


def test_entrees_refusees():
    with pytest.raises(ValueError):
        poteau_nu_max(0.20, 0.20, 5, 8)  # trop élancé
    with pytest.raises(ValueError):
        poteau_nu_max(0.30, 0.30, 2.1, 1)  # acier insuffisant
    with pytest.raises(ValueError):
        flexion_simple(-10, 0.3, 0.45)
    with pytest.raises(ValueError):
        Materiaux(fc28=60)
