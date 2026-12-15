"""Natural isotope abundance and exact M+1/M+2 shifts of measured lipid ions."""
from functools import lru_cache
from math import prod

import numpy as np

from lipid_ms import _parse

ISOTOPE={
    "C":[(1,1.00335484,.0107/.9893)],"H":[(1,1.00627675,.000115/.999885)],
    "N":[(1,.99703489,.00364/.99636)],"O":[(1,1.004217,.00038/.99757),(2,2.004245,.00205/.99757)],
    "S":[(1,.999388,.0075/.9499),(2,1.995796,.0425/.9499)],
    "K":[(2,1.998119,.0673/.9326)],"Cl":[(2,1.99705,.2424/.7576)]
}
MAJOR = {"C": .9893, "H": .999885, "N": .99636, "O": .99757, "S": .9499,
         "Cl": .7576, "K": .9326, "Li": .9241}


@lru_cache(maxsize=2048)
def isotope_envelope(formula):
    """Return the M0 fraction and M+1/M+2 fine structure as ratios to M0.

    D is a fixed, isotopically pure label. Purity corrections require the supplier's enrichment.
    """
    atoms = _parse(formula)
    fraction = prod(major ** atoms.get(element, 0) for element, major in MAJOR.items())
    candidates = [{0.: 1.}, {}, {}]
    for element, terms in ISOTOPE.items():
        for _ in range(atoms.get(element, 0)):
            for order in (2, 1):
                for step, shift, ratio in terms:
                    if step <= order:
                        for other, weight in candidates[order - step].items():
                            key = round(shift + other, 7)
                            candidates[order][key] = candidates[order].get(key, 0) + ratio * weight
    return fraction, tuple(tuple(sorted(dist.items())) for dist in candidates[1:])


def isotope_cosine(abundance):
    measured = [(row["observed_ratio"] or 0.,row["expected_ratio"]) for row in (abundance["M1"],abundance["M2"])
                if row["expected_ratio"] and row["observed_ratio"] is not None]
    if not measured:
        return None
    left,right = np.array([(1.,1.),*measured]).T
    return float(left @ right / (np.linalg.norm(left) * np.linalg.norm(right)))


def isotope_conflict(abundance):
    """An observed isotope must also agree in ratio; M0 dominates the cosine."""
    return any(row["observed_ratio"] and row["expected_ratio"] and
               not .25*row["expected_ratio"] <= row["observed_ratio"] <= 4*row["expected_ratio"]
               for row in (abundance["M1"],abundance["M2"]))
