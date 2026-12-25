"""Detached, serializable titration results in calculation order."""

import csv
import json
from dataclasses import asdict, dataclass
from io import StringIO
from typing import Optional

from pypka.site_id import SiteID


@dataclass
class SiteSample:
    ph: float
    sampled_protonation: float
    analytical_protonation: Optional[float]
    tautomer_probabilities: list[float]
    most_probable_tautomer: int
    final_state: int

    @classmethod
    def from_site(cls, site, ph):
        estimate = site.getAnalyticalProt(ph)
        return cls(
            ph=float(ph),
            sampled_protonation=float(site.getSampledProt(ph)),
            analytical_protonation=None if estimate is None else float(estimate),
            tautomer_probabilities=[float(p) for p in site.getTautsProb(ph)],
            most_probable_tautomer=int(site.most_prob_states[ph]),
            final_state=int(site.getFinalState(ph)),
        )


@dataclass
class SiteResult:
    site_id: SiteID
    residue_name: str
    pka: Optional[float]
    transitions: list[float]
    samples: list[SiteSample]


@dataclass
class TitrationSample:
    ph: float
    mean_protonation: float
    charge: Optional[float]
    mc_steps: int
    mc_diagnostics: dict


@dataclass
class IsoelectricPointLimit:
    ph: float
    direction: str
    charge: float


def _export(text, path):
    if path is not None:
        with open(path, "w", encoding="utf-8", newline="") as output:
            output.write(text)
    return text


@dataclass
class TitrationResults:
    sites: list[SiteResult]
    samples: list[TitrationSample]
    isoelectric_point: Optional[float]
    isoelectric_point_limit: Optional[IsoelectricPointLimit]

    @classmethod
    def from_titration(cls, calculation):
        if not calculation.mc_steps_by_ph:
            raise ValueError("Titration results require a completed Monte Carlo run")
        curve = calculation.getTotalProtonationCurve()
        diagnostics = getattr(calculation, "mc_diagnostics", {})
        charges = {}
        if calculation.config.pypka_params["sites"] == "all" and not getattr(
            calculation, "_missing_charge_metadata", False
        ):
            charges = calculation.getTitrationCurve()
        samples = [
            TitrationSample(
                ph=float(ph),
                mean_protonation=float(mean),
                charge=float(charges[ph]) if ph in charges else None,
                mc_steps=int(calculation.mc_steps_by_ph[ph]),
                mc_diagnostics=dict(diagnostics.get(ph, {})),
            )
            for ph, mean in curve.items()
        ]
        sites = [
            SiteResult(
                site_id=SiteID.from_site(site),
                residue_name=site.getName(),
                pka=None if site.pK is None else float(site.pK),
                transitions=[float(value) for value in site.getpKs()],
                samples=[SiteSample.from_site(site, ph) for ph in curve],
            )
            for site in calculation
        ]
        pi = calculation.isoelectric_point
        limit = None
        if calculation.isoelectric_point_limit is not None:
            ph, direction, charge = calculation.isoelectric_point_limit
            limit = IsoelectricPointLimit(float(ph), direction, float(charge))
        return cls(sites, samples, None if pi is None else float(pi), limit)

    def to_dict(self):
        return asdict(self)

    def to_json(self, path=None):
        return _export(json.dumps(self.to_dict(), indent=2, allow_nan=False), path)

    def to_csv(self, path=None):
        """One row per site and sampled pH, with arrays encoded as JSON."""
        output = StringIO()
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(
            [
                "chain",
                "residue_number",
                "insertion_code",
                "terminal",
                "residue_name",
                "pka",
                "transitions",
                "ph",
                "sampled_protonation",
                "analytical_protonation",
                "tautomer_probabilities",
                "most_probable_tautomer",
                "final_state",
                "mc_steps",
                "mc_diagnostics",
                "mean_protonation",
                "charge",
                "isoelectric_point",
                "pi_limit_ph",
                "pi_limit_direction",
                "pi_limit_charge",
            ]
        )
        limit = self.isoelectric_point_limit
        for site in self.sites:
            identity = site.site_id
            for sample, total in zip(site.samples, self.samples):
                writer.writerow(
                    [
                        identity.chain,
                        identity.residue_number,
                        identity.insertion_code,
                        identity.terminal,
                        site.residue_name,
                        site.pka,
                        json.dumps(site.transitions),
                        sample.ph,
                        sample.sampled_protonation,
                        sample.analytical_protonation,
                        json.dumps(sample.tautomer_probabilities),
                        sample.most_probable_tautomer,
                        sample.final_state,
                        total.mc_steps,
                        json.dumps(total.mc_diagnostics),
                        total.mean_protonation,
                        total.charge,
                        self.isoelectric_point,
                        limit.ph if limit else None,
                        limit.direction if limit else None,
                        limit.charge if limit else None,
                    ]
                )
        return _export(output.getvalue(), path)
