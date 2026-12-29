"""Original end-to-end regression set.

Not collected by default; run it with ``pixi run -e delphi test_old_full``.
"""

from pathlib import Path

import pytest

from pypka import Titration
from tests.test_end_to_end import NUMERIC_TOLERANCE, check_cli_case

pytest.importorskip("delphi4py")

FIXTURES = Path(__file__).resolve().parents[1]
ncpus = 4


def check_api_result(calculation, expected):
    sites = list(calculation)
    assert len(sites) == len(expected)
    for site, (name, number, pka, state, probability) in zip(sites, expected):
        assert (site.res_name, site.res_number) == (name, number)
        assert site.pK == pytest.approx(pka, abs=NUMERIC_TOLERANCE)
        label, value = site.getProtState(7)
        assert label == state
        assert value == pytest.approx(probability, abs=NUMERIC_TOLERANCE)


def check_single_ph(calculation, expected, pH):
    sites = list(calculation)
    assert len(sites) == len(expected)
    for site, (name, number, tautomer, probabilities, final, mean) in zip(
        sites, expected
    ):
        assert (site.res_name, site.res_number) == (name, number)
        assert site.pK is None
        assert site.getProtState(pH) == ("undefined", "pk Not In Range")
        index, values = site.getMostProbTaut(pH)
        assert index == tautomer
        assert values == pytest.approx(probabilities, abs=NUMERIC_TOLERANCE)
        assert site.getFinalState(pH) == final
        assert site.getTitrationCurve() == pytest.approx(
            {pH: mean}, abs=NUMERIC_TOLERANCE
        )


CLI_CASES = [
    "ktp/ktp_gro",
    "ktp/ktp_pdb_allsites",
    "ktp/ktp_pdb_allsites_noclean",
    "ktp/ktp_pdb_onlytermini",
    "ktp/ktp_pdb_onlytermini_noclean",
    "lyso/lyso_pdb_sites",
    "lyso/lyso_pdb_sites_noclean",
    "proteins/5J6W",
]

SLOW_CLI_CASES = [
    "lyso/lyso_gro",
    "lyso/lyso_pdb_all",
    "lyso/lyso_pdb_all_noclean",
    "lyso/lyso_multichain_all",
    "lyso/lyso_multichain_sites",
    "pHLIP/pHLIP_gro",
    "pHLIP/pHLIP_pdb_all",
    "nucleic_acids/nucleosome",
    "nucleic_acids/crispr",
    "isoletric_point/P00698",
    "isoletric_point/P00921",
    "proteins/2A25",
    "proteins/4A60",
    "proteins/4ZKS",
    "proteins/1S5M",
    "proteins/4NU1",
]


@pytest.mark.parametrize(
    "case",
    CLI_CASES + [pytest.param(c, marks=pytest.mark.slow) for c in SLOW_CLI_CASES],
)
def test_cli(case, tmp_path):
    # These frozen references predate the no-flips default.
    check_cli_case(case, tmp_path, legacy_preparation=True)


class TestAPI(object):
    @pytest.fixture(autouse=True)
    def isolated_directory(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)

    def test_api_ktp_gro(self):
        results = [
            ("NTR", 5001, 7.932515230635335, "undefined", 0.8954064318344567),
            ("TYR", 1, 9.884779718110096, "protonated", 0.9986978698182121),
            ("CTR", 5002, 2.8373655675051106, "deprotonated", 6.875997409570579e-05),
        ]
        parameters = {
            "structure": str(FIXTURES / "ktp/ktp_gro/ktp.gro"),
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "temp": 310,
            "grid_fill": 0.8,
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "pH": "-5,15",
            "pHstep": 0.2,
            "logfile": "LOGFILE",
            "scaleM": 4,
            "scaleP": 1,
            "gsize": 81,
            "convergence": 0.01,
            "nlit": 500,
            "cutoff": -1,
            "relfac": 0.0,
            "output": "pKas.out",
            "clean_pdb": False,
        }
        sites = {"A": ("1N", "1", "2C")}
        pKa = Titration(parameters, sites=sites)
        check_api_result(pKa, results)

    def test_api_ktp_pdb_allsites_clean(self):
        results = [
            ("NTR", 5001, 7.933422352784083, "undefined", 0.8959021976401332),
            ("TYR", 1, 9.78407854584052, "protonated", 0.9983475157921265),
            ("CTR", 5002, 3.010253456221198, "deprotonated", 0.00010237855405755827),
        ]
        parameters = {
            "structure": str(FIXTURES / "ktp/ktp_pdb_allsites/ktp.pdb"),
            "clean_pdb": "yes",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "temp": 310,
            "grid_fill": 0.8,
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "pH": "0,15",
            "pHstep": 0.2,
            "logfile": "LOGFILE",
            "scaleM": 4,
            "scaleP": 1,
            "gsize": 81,
            "convergence": 0.01,
            "nlit": 300,
            "cutoff": -1,
            "relfac": 0.0,
            "output": "pKas.out",
            "clean_pdb": True,
            "remove_hs": False,
        }
        sites = "all"
        pKa = Titration(parameters, sites=sites)
        check_api_result(pKa, results)

    def test_api_ktp_pdb_allsites_noclean(self):
        results = [
            ("NTR", 5001, 7.932515230635335, "undefined", 0.8954064318344567),
            ("TYR", 1, 9.884779718110096, "protonated", 0.9986978698182121),
            ("CTR", 5002, 2.8373655675051106, "deprotonated", 6.875997409570579e-05),
        ]
        parameters = {
            "structure": str(
                FIXTURES / "ktp/ktp_pdb_allsites_noclean/ktp_noclean.pdb"
            ),  # MANDATORY
            "clean_pdb": "no",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "temp": 310,
            "grid_fill": 0.8,
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "pH": "-5,15",
            "pHstep": 0.2,
            "logfile": "LOGFILE",
            "scaleM": 4,
            "scaleP": 1,
            "gsize": 81,
            "convergence": 0.01,
            "nlit": 500,
            "cutoff": -1,
            "relfac": 0.0,
            "output": "pKas.out",
            "clean_pdb": False,
        }
        sites = "all"
        pKa = Titration(parameters, sites=sites)
        check_api_result(pKa, results)

    def test_api_ktp_pdb_onlytermini(self):
        results = [
            ("NTR", 5001, 7.929893672651211, "undefined", 0.8950914882162796),
            ("CTR", 5002, 3.0073796144818266, "deprotonated", 0.00010170339324314826),
        ]
        parameters = {
            "structure": str(FIXTURES / "ktp/ktp_pdb_onlytermini/ktp.pdb"),  # MANDATORY
            "clean_pdb": "yes",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "temp": 310,
            "grid_fill": 0.8,
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "pH": "0,15",
            "pHstep": 0.25,
            "logfile": "LOGFILE",
            "scaleM": 4,
            "scaleP": 1,
            "gsize": 81,
            "convergence": 0.01,
            "nlit": 300,
            "cutoff": -1,
            "relfac": 0.0,
            "output": "pKas.out",
            "clean_pdb": True,
            "remove_hs": False,
        }
        sites = {" ": ("1N", "2C")}
        pKa = Titration(parameters, sites=sites)
        check_api_result(pKa, results)

    def test_api_ktp_pdb_onlytermini_noclean(self):
        results = [
            ("NTR", 5001, 8.199054937290231, "protonated", 0.9405274528487423),
            ("CTR", 5002, 3.099830508474576, "deprotonated", 0.00012582758427877238),
        ]
        parameters = {
            "structure": str(
                FIXTURES / "ktp/ktp_pdb_onlytermini_noclean/ktp_noclean.pdb"
            ),  # MANDATORY
            "clean_pdb": "no",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "temp": 310,
            "grid_fill": 0.8,
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "pH": "0,15",
            "pHstep": 0.25,
            "logfile": "LOGFILE",
            "scaleM": 4,
            "scaleP": 1,
            "gsize": 81,
            "convergence": 0.01,
            "nlit": 300,
            "cutoff": -1,
            "relfac": 0.0,
            "output": "pKas.out",
            "clean_pdb": False,
        }
        sites = {" ": ("1N", "2C")}
        pKa = Titration(parameters, sites=sites)

        check_api_result(pKa, results)

    @pytest.mark.slow
    def test_api_antibody(self):
        results = [
            ("NTR", 5001, 4, (0.89484, 0.89484), 3, 0.89484),
            ("GLU", 6, 5, (0.998755, 0.998755), 4, 0.001245),
            ("SER", 7, 3, (1.0, 0.45977), 2, 1.0),
            ("SER", 17, 3, (1.0, 0.340465), 1, 1.0),
            ("SER", 21, 3, (1.0, 0.460155), 2, 1.0),
            ("CYS", 22, 2, (0.9967, 0.35786), 0, 0.9967),
            ("SER", 25, 2, (1.0, 0.459765), 1, 1.0),
            ("LYS", 218, 4, (0.999955, 0.999955), 3, 0.999955),
            ("SER", 219, 1, (1.0, 0.44847), 1, 1.0),
            ("CTR", 5220, 5, (0.99986, 0.99986), 4, 0.00014),
            ("CYS", 220, 3, (0.99885, 0.37077), 2, 0.99885),
            ("NTR", 5001, 4, (0.89283, 0.89283), 3, 0.89283),
            ("THR", 5, 3, (1.0, 0.5011), 2, 1.0),
            ("SER", 7, 1, (1.0, 0.43981), 0, 1.0),
            ("SER", 9, 3, (1.0, 0.416365), 2, 1.0),
            ("SER", 12, 3, (1.0, 0.362985), 2, 1.0),
            ("SER", 14, 2, (1.0, 0.37886), 2, 1.0),
            ("ASP", 17, 5, (0.99971, 0.99971), 4, 0.00029),
            ("THR", 20, 3, (1.0, 0.400005), 1, 1.0),
            ("THR", 22, 3, (1.0, 0.35929), 0, 1.0),
            ("CYS", 23, 2, (0.991315, 0.35865), 1, 0.991315),
            ("GLU", 214, 5, (0.9982, 0.9982), 4, 0.0018),
            ("CTR", 5215, 5, (0.999845, 0.999845), 4, 0.000155),
            ("CYS", 215, 2, (0.998865, 0.37661), 0, 0.998865),
            ("NTR", 5332, 4, (0.855265, 0.855265), 3, 0.855265),
            ("HIS", 332, 2, (0.884845, 0.720805), 0, 0.115155),
            ("THR", 333, 2, (1.0, 0.474225), 1, 1.0),
            ("CYS", 336, 3, (0.98516, 0.333275), 1, 0.98516),
            ("GLU", 340, 5, (0.998305, 0.998305), 4, 0.001695),
            ("CYS", 525, 1, (0.958745, 0.33892), 0, 0.958745),
            ("CTR", 5527, 5, (0.999955, 0.999955), 4, 4.5e-05),
            ("LYS", 527, 4, (0.99988, 0.99988), 3, 0.99988),
        ]
        params = {
            "structure": str(FIXTURES / "proteins/Ab269/Ab269-RBD.pdb"),
            "preserve_heavy_atoms": False,
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "epsin": 15,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "7",
            "structure_output": ("Ab269-RBD_7.pdb", 7, "AMBER"),
        }
        pKa = Titration(params)

        check_single_ph(pKa, results, pH=7)
        assert (
            Path("Ab269-RBD_7.pdb").read_bytes()
            == (FIXTURES / "proteins/Ab269/Ab269-RBD_7.pdb").read_bytes()
        )

    def test_api_penta_asp(self):
        results = [
            ("ASP", 4, 5, (0.879815, 0.879815), 4, 0.120185),
        ]
        params = {
            "structure": str(FIXTURES / "penta/ASP/asp1.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "4.2",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": [4]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=4.2)

        results = [
            ("ASP", 4, 1, (0.56113, 0.337105), 0, 0.56113),
        ]
        params["structure"] = str(FIXTURES / "penta/ASP/asp2.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=4.2)

    def test_api_penta_ctr(self):
        results = [
            ("CTR", 5006, 5, (0.886665, 0.886665), 4, 0.113335),
        ]
        params = {
            "structure": str(FIXTURES / "penta/CTR/ctr1.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "4.0",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["6C"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=4.0)

        results = [
            ("CTR", 5006, 5, (0.572545, 0.572545), 4, 0.427455),
        ]
        params["structure"] = str(FIXTURES / "penta/CTR/ctr2.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=4.0)

    def test_api_penta_cys(self):
        results = [
            ("CYS", 4, 3, (0.9261, 0.47957), 1, 0.9261),
        ]
        params = {
            "structure": str(FIXTURES / "penta/CYS/protein_000.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "8.2",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["4"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=8.2)

        results = [
            ("CYS", 4, 2, (0.61002, 0.288565), 0, 0.61002),
        ]
        params["structure"] = str(FIXTURES / "penta/CYS/protein_001.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=8.2)

    def test_api_penta_glu(self):
        results = [
            ("GLU", 4, 5, (0.732755, 0.732755), 4, 0.267245),
        ]
        params = {
            "structure": str(FIXTURES / "penta/GLU/protein_000.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "4.5",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["4"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=4.5)

        results = [
            ("GLU", 4, 5, (0.55146, 0.55146), 0, 0.44854),
        ]
        params["structure"] = str(FIXTURES / "penta/GLU/protein_003.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=4.5)

    def test_api_penta_his(self):
        results = [
            ("HIS", 4, 3, (0.861285, 0.861285), 2, 0.861285),
        ]
        params = {
            "structure": str(FIXTURES / "penta/HIS/protein_000.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "6.2",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["4"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=6.2)

        results = [
            ("HIS", 4, 2, (0.933485, 0.900285), 1, 0.066515),
        ]
        params["structure"] = str(FIXTURES / "penta/HIS/protein_003.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=6.2)

    def test_api_penta_lys(self):
        results = [
            ("LYS", 4, 2, (0.6518, 0.219305), 2, 0.3482),
        ]
        params = {
            "structure": str(FIXTURES / "penta/LYS/protein_000.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "10.7",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["4"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=10.7)

        results = [
            ("LYS", 4, 2, (0.89732, 0.71311), 1, 0.10268),
        ]
        params["structure"] = str(FIXTURES / "penta/LYS/protein_006.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=10.7)

    def test_api_penta_ntr(self):
        results = [
            ("NTR", 5001, 4, (0.60819, 0.60819), 3, 0.60819),
        ]
        params = {
            "structure": str(FIXTURES / "penta/NTR/protein_000.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "7.7",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["1N"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=7.7)

        results = [
            ("NTR", 5001, 2, (0.73494, 0.445705), 3, 0.26506),
        ]
        params["structure"] = str(FIXTURES / "penta/NTR/protein_007.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=7.7)

    def test_api_penta_tyr(self):
        results = [
            ("TYR", 4, 3, (0.52735, 0.52735), 2, 0.47265),
        ]
        params = {
            "structure": str(FIXTURES / "penta/TYR/protein_001.gro"),
            "ncpus": ncpus,
            "mc_convergence": "disabled",
            "pb_solver": "delphi4py",
            "epsin": 2,
            "ionicstr": 0.1,
            "pbc_dimensions": 0,
            "pH": "9.5",
            "clean_pdb": False,
            "sts": "sts_cphmd",
        }
        sites = {"A": ["4"]}
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=9.5)

        results = [
            ("TYR", 4, 2, (0.76505, 0.391005), 2, 0.76505),
        ]
        params["structure"] = str(FIXTURES / "penta/TYR/protein_005.gro")
        pKa = Titration(params, sites=sites)
        check_single_ph(pKa, results, pH=9.5)


# class TestBuilder(object):
#    def test_lyso_pH0(self):
#        outfile = "amber1.pdb"
#
#        parameters = {
#            "structure": "builder/4lzt.pdb",
#            "epsin": 15,
#            "ionicstr": 0.1,
#            "pbc_dimensions": 0,
#            "ncpus": ncpus,
#            "output": "pKas.out",
#            "titration_output": "titration.out",
#            "structure_output": (outfile, 1, "amber"),
#        }
#        pKa = Titration(parameters)
#        checkStructureOutput(outfile)
#
#    def test_lyso_pH7(self):
#        outfile = "amber7.pdb"
#
#        parameters = {
#            "structure": "builder/4lzt.pdb",
#            "epsin": 15,
#            "ionicstr": 0.1,
#            "pbc_dimensions": 0,
#            "ncpus": ncpus,
#            "output": "pKas.out",
#            "titration_output": "titration.out",
#            "structure_output": (outfile, 7, "amber"),
#        }
#        pKa = Titration(parameters)
#        checkStructureOutput(outfile)
#
#    def test_lyso_pH12(self):
#        outfile = "amber12.pdb"
#
#        parameters = {
#            "structure": "builder/4lzt.pdb",
#            "epsin": 15,
#            "ionicstr": 0.1,
#            "pbc_dimensions": 0,
#            "ncpus": ncpus,
#            "output": "pKas.out",
#            "titration_output": "titration.out",
#            "structure_output": (outfile, 12, "amber"),
#        }
#        pKa = Titration(parameters)
#        checkStructureOutput(outfile)
#
#    def test_lyso_pH12_gromos(self):
#        outfile = "gromos12.pdb"
#
#        parameters = {
#            "structure": "builder/4lzt.pdb",
#            "epsin": 15,
#            "ionicstr": 0.1,
#            "pbc_dimensions": 0,
#            "ncpus": ncpus,
#            "output": "pKas.out",
#            "titration_output": "titration.out",
#            "structure_output": (outfile, 12, "gromos_CpH"),
#        }
#        pKa = Titration(parameters)
#        checkStructureOutput(outfile)
