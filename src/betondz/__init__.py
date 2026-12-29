"""betondz : calcul de sections en béton armé selon le CBA 93 (Algérie).

Unités d'entrée : m, kN, kN.m, MPa. Sections d'acier en cm² (cm²/m pour les cadres).
"""

from dataclasses import dataclass
from math import sqrt

__version__ = "0.1.0"

ES = 200_000.0  # module d'élasticité de l'acier (MPa)


def _positif(**valeurs):
    for nom, v in valeurs.items():
        if not v > 0:
            raise ValueError(f"{nom} doit être strictement positif (reçu : {v})")


@dataclass(frozen=True)
class Materiaux:
    """Béton fc28 et acier fe (MPa), avec les coefficients de sécurité.

    Situation durable : gamma_b=1.5, gamma_s=1.15. Accidentelle : 1.15 et 1.0.
    theta : 1 si la durée d'application des charges dépasse 24 h.
    """

    fc28: float = 25.0
    fe: float = 400.0
    gamma_b: float = 1.5
    gamma_s: float = 1.15
    theta: float = 1.0

    def __post_init__(self):
        _positif(fc28=self.fc28, fe=self.fe, gamma_b=self.gamma_b,
                 gamma_s=self.gamma_s, theta=self.theta)
        if self.fc28 > 40:
            raise ValueError("fc28 > 40 MPa : hors du domaine de cette version")

    @property
    def ft28(self):
        return 0.6 + 0.06 * self.fc28

    @property
    def fbu(self):
        return 0.85 * self.fc28 / (self.theta * self.gamma_b)

    @property
    def fsu(self):
        return self.fe / self.gamma_s


def combinaison_elu(g, q):
    """Combinaison fondamentale 1,35 G + 1,5 Q."""
    return 1.35 * g + 1.5 * q


@dataclass(frozen=True)
class Flexion:
    mu: float
    mu_limite: float
    alpha: float
    z: float           # m
    as_tendu: float    # cm², calcul
    as_comprime: float  # cm², calcul
    as_min: float      # cm², condition de non-fragilité

    @property
    def as_retenu(self):
        return max(self.as_tendu, self.as_min)


def flexion_simple(mu_knm, b, d, mat=Materiaux(), d_prime=0.05):
    """Section rectangulaire en flexion simple à l'ELU (diagramme rectangulaire)."""
    _positif(mu_knm=mu_knm, b=b, d=d, d_prime=d_prime)
    m = mu_knm / 1000
    fbu, fsu = mat.fbu, mat.fsu
    alpha_l = 0.0035 / (0.0035 + fsu / ES)
    mu_l = 0.8 * alpha_l * (1 - 0.4 * alpha_l)
    mu = m / (b * d**2 * fbu)
    as_min = 0.23 * b * d * mat.ft28 / mat.fe

    if mu <= mu_l:
        alpha = 1.25 * (1 - sqrt(1 - 2 * mu))
        z = d * (1 - 0.4 * alpha)
        a_s, a_sc = m / (z * fsu), 0.0
    else:
        alpha = alpha_l
        if d_prime >= alpha * d:
            raise ValueError("aciers comprimés hors de la zone comprimée")
        z = d * (1 - 0.4 * alpha)
        m_l = mu_l * b * d**2 * fbu
        sigma_sc = min(ES * 0.0035 * (alpha * d - d_prime) / (alpha * d), fsu)
        a_sc = (m - m_l) / ((d - d_prime) * sigma_sc)
        a_s = m_l / (z * fsu) + a_sc * sigma_sc / fsu
    return Flexion(mu, mu_l, alpha, z, a_s * 1e4, a_sc * 1e4, as_min * 1e4)


@dataclass(frozen=True)
class Tranchant:
    tau_u: float         # MPa
    tau_limite: float    # MPa
    at_sur_st: float     # cm²/m
    st_max: float        # m

    @property
    def beton_verifie(self):
        return self.tau_u <= self.tau_limite


def effort_tranchant(vu_kn, b, d, mat=Materiaux(), fet=235.0, fissuration_nuisible=False):
    """Cadres droits, flexion simple, sans reprise de bétonnage (k = 1)."""
    _positif(vu_kn=vu_kn, b=b, d=d, fet=fet)
    tau = vu_kn / 1000 / (b * d)
    if fissuration_nuisible:
        limite = min(0.15 * mat.fc28 / mat.gamma_b, 4.0)
    else:
        limite = min(0.20 * mat.fc28 / mat.gamma_b, 5.0)
    calcul = b * (tau - 0.3 * min(mat.ft28, 3.3)) / (0.9 * fet / mat.gamma_s)
    minimum = 0.4 * b / fet
    return Tranchant(tau, limite, max(calcul, minimum) * 1e4, min(0.9 * d, 0.40))


def poteau_nu_max(a, b, lf, as_cm2, mat=Materiaux(), charges_avant_90j=False):
    """Effort normal ultime (kN) d'un poteau rectangulaire en compression centrée.

    a, b : côtés (m) ; lf : longueur de flambement (m). Élancement limité à 70.
    """
    _positif(a=a, b=b, lf=lf, as_cm2=as_cm2)
    elancement = lf * sqrt(12) / min(a, b)
    if elancement > 70:
        raise ValueError(f"élancement {elancement:.1f} > 70 : méthode non applicable")
    if elancement <= 50:
        coef = 0.85 / (1 + 0.2 * (elancement / 35) ** 2)
    else:
        coef = 0.60 * (50 / elancement) ** 2
    if charges_avant_90j:
        coef /= 1.10
    mini, maxi = poteau_as_limites(a, b)
    if not mini <= as_cm2 <= maxi:
        raise ValueError(f"As doit être entre {mini:.2f} et {maxi:.2f} cm²")
    br = (a - 0.02) * (b - 0.02)
    nu = coef * (br * mat.fc28 / (0.9 * mat.gamma_b) + as_cm2 * 1e-4 * mat.fsu)
    return nu * 1000


def poteau_as_limites(a, b):
    """Sections d'acier minimale et maximale (cm²), hors exigences sismiques RPA."""
    _positif(a=a, b=b)
    aire = a * b * 1e4
    return max(4 * 2 * (a + b), 0.002 * aire), 0.05 * aire
