# betondz

Calcul de sections en béton armé selon le **CBA 93** (Algérie), en Python, sans dépendance.

*Open-source reinforced concrete section design based on the Algerian CBA 93 code.*

## Contenu

- Flexion simple à l'ELU, avec ou sans aciers comprimés, et non-fragilité
- Effort tranchant : contrainte limite, cadres droits, espacement maximal
- Poteaux rectangulaires en compression centrée (élancement ≤ 70)

## Installation

```
pip install .
```

## Exemple

```python
from betondz import Materiaux, flexion_simple

r = flexion_simple(mu_knm=150, b=0.30, d=0.45, mat=Materiaux(fc28=25, fe=400))
print(round(r.as_retenu, 2), "cm²")  # 10.61 cm²
```

Unités : m, kN, kN.m, MPa ; aciers en cm² (cm²/m pour les cadres).

## Limites

Version initiale. **Non couverts** : RPA (exigences sismiques), ELS, flexion composée,
pieux, dalles. Les résultats doivent être vérifiés par un ingénieur qualifié
avant tout usage sur un ouvrage réel.

## Tests

```
pip install -e . pytest
pytest
```

Développé avec l'aide de Claude. Licence MIT.
