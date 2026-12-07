"""Unit test for converting sets of statistic values into significances."""

import argparse
import copy
import itertools
import unittest

import numpy as np
from utils import simple_exit

from pycbc import conversions as conv
from pycbc.events import significance


def parse_args(args):
    # Helper function to convert a list of flags/options into
    # an arguments structure
    parser = argparse.ArgumentParser()
    significance.insert_significance_option_group(parser)
    return parser, parser.parse_args(args)


ifos = ["H1", "L1", "V1"]
# What combinations of the ifos can we make?
combos = []
for nifos in np.arange(len(ifos)) + 1:
    combos += ["".join(c) for c in itertools.combinations(ifos, nifos)]


class SignificanceParserTest(unittest.TestCase):
    def setUp(self):
        # Set up some things we will want to use in the tests:
        self.maxDiff = None
        self.ifos = copy.copy(ifos)
        self.combos = copy.copy(combos)


# Tuples of inputs and the errors they should create
tests_which_sysexit = []

# Try to use a calculation method which doesn't exist
tests_which_sysexit.append(
    (["--far-calculation-method", "H1L1:nonexistent_method"], "method_doesnt_exist")
)

# Try to set a fit threshold when using n_louder method
tests_which_sysexit.append((["--fit-threshold", "H1L1:6"], "n_louder_with_threshold"))

# Try to set a fit function when using n_louder method
tests_which_sysexit.append(
    (["--fit-function", "H1L1:exponential"], "function_with_n_louder")
)

# Try to set a fit threshold which is not a number
tests_which_sysexit.append(
    (["--fit-threshold", "H1L1:not_a_number"], "threshold_not_a_number")
)

# Try to set a fit function which isn't expected
tests_which_sysexit.append(
    (
        [
            "--far-calculation-method",
            "H1L1:trigger_fit",
            "--fit-function",
            "H1L1:spanish_inquisition",
        ],
        "function_doesnt_exist",
    )
)

# Try to set an IFAR limit which is negative
tests_which_sysexit.append((["--limit-ifar", "H1:-1865"], "ifar_negative"))

# Try to set an IFAR limit which is not a number
tests_which_sysexit.append((["--limit-ifar", "H1L1:not_a_number"], "ifar_not_a_number"))

# Dynamically add sysexit tests into the class
for test_sysexit in tests_which_sysexit:
    parser, args = parse_args(test_sysexit[0])

    def check_sysexit_test(self, a=args, p=parser):
        with self.assertRaises(SystemExit):
            significance.check_significance_options(a, p)

    setattr(
        SignificanceParserTest, "test_parser_" + test_sysexit[1], check_sysexit_test
    )


# Set up the default values of the output dictionary, we will edit this
# for each test
default_dict = {}
# Default Values
for combo in combos:
    default_dict[combo] = copy.deepcopy(significance._default_opt_dict)

tests_which_pass = []

# Does passing no options return the default dictionary?
tests_which_pass.append(([], default_dict, "default_vals"))

# Try to add a detector combination which does not exist
# - should return dictionary including the nonexistent combination
# as we want to be able to give combos to scripts where they aren't valid
extra_combo_dict = copy.deepcopy(default_dict)
extra_combo_dict["H1G1"] = {}
extra_combo_dict["H1G1"]["method"] = "trigger_fit"
extra_combo_dict["H1G1"]["fit_function"] = None
extra_combo_dict["H1G1"]["fit_threshold"] = 6.0
extra_combo_dict["H1G1"]["far_limit"] = 0.0
tests_which_pass.append(
    (
        ["--far-calculation-method", "H1G1:trigger_fit", "--fit-threshold", "H1G1:6"],
        extra_combo_dict,
        "extra_combo",
    )
)

# Supply different methods for the different combinations, and check that
# they are taken in properly
test_dict = copy.deepcopy(default_dict)
test_dict["H1L1"]["method"] = "trigger_fit"
test_dict["H1"]["method"] = "trigger_fit"
test_dict["L1"]["method"] = "trigger_fit"
test_dict["H1L1"]["fit_function"] = "power"
test_dict["H1"]["fit_function"] = "rayleigh"
test_dict["L1"]["fit_function"] = "exponential"
test_dict["H1L1"]["fit_threshold"] = 6
test_dict["H1"]["fit_threshold"] = 5.5
test_dict["L1"]["fit_threshold"] = 5
test_dict["H1L1"]["far_limit"] = 0
test_dict["H1"]["far_limit"] = conv.sec_to_year(1.0)
test_dict["L1"]["far_limit"] = 0

calc_methods = ["H1L1:trigger_fit", "H1:trigger_fit", "L1:trigger_fit"]
functions = ["H1L1:power", "H1:rayleigh", "L1:exponential"]
thresholds = ["H1L1:6", "H1:5.5", "L1:5"]
ifar_limits = ["H1:1"]
tests_which_pass.append(
    (
        [
            "--far-calculation-method",
            *calc_methods,
            "--fit-function",
            *functions,
            "--fit-threshold",
            *thresholds,
            "--limit-ifar",
            *ifar_limits,
        ],
        test_dict,
        "different_combos",
    )
)

# Dynamically add value tests for the parser
for test_values in tests_which_pass:
    parser, args = parse_args(test_values[0])

    def digest_values_test(self, a=args, tv=test_values[1]):
        method_dict = significance.digest_significance_options(self.combos, a)
        self.assertEqual(method_dict, tv)

    setattr(
        SignificanceParserTest,
        "test_parser_values_" + test_values[2],
        digest_values_test,
    )


class SignificanceMethodTest(unittest.TestCase):
    def setUp(self):
        self.test_fg_stat = np.random.normal(loc=5, scale=2, size=50)
        self.test_bg_stat = np.random.normal(loc=5, scale=2, size=500)
        self.dec_facs = np.ones_like(self.test_bg_stat)


method_functions = {"n_louder": [None], "trigger_fit": ["exponential", "rayleigh"]}

# Dynamically add method tests into the class
for method in significance._significance_meth_dict:
    for function in method_functions[method]:
        method_dict = {}
        method_dict["method"] = method
        method_dict["fit_function"] = function
        method_dict["fit_threshold"] = None if not function else 0

        def meth_test(self, md=method_dict):
            bg_n_louder, fg_n_louder, sig_info = significance.get_n_louder(
                self.test_bg_stat, self.test_fg_stat, self.dec_facs, **md
            )

            back_stat_sort = np.argsort(self.test_bg_stat)
            back_far_sort = np.argsort(bg_n_louder)

            fore_stat_sort = np.argsort(self.test_fg_stat)
            fore_far_sort = np.argsort(fg_n_louder)

            # Basic sanity check - there should be one n_louder value
            # per stat value
            self.assertEqual(len(bg_n_louder), len(self.test_bg_stat))
            self.assertEqual(len(fg_n_louder), len(self.test_fg_stat))

            # None of the output should be NaN or infinite
            self.assertTrue(np.isfinite(bg_n_louder).all())
            self.assertTrue(np.isfinite(fg_n_louder).all())

            # The background stat value order should be the reverse of the
            # n_louder order
            back_stat_sort = np.argsort(self.test_bg_stat)
            back_far_sort = np.argsort(bg_n_louder)
            self.assertTrue(np.array_equal(back_stat_sort, back_far_sort[::-1]))

            fore_stat_sort = np.argsort(self.test_fg_stat)
            fore_far_sort = np.argsort(fg_n_louder)
            # As fg events could have an equal number of louder bg events,
            # argsort be the opposite way round for the far sort and stat
            # sort. So we need to use the recovered n_louder as the equal
            # equality test array
            self.assertTrue(
                np.array_equal(
                    fg_n_louder[fore_stat_sort], fg_n_louder[fore_far_sort][::-1]
                )
            )

            # Tests on the significance info output dictionary
            self.assertTrue(isinstance(sig_info, dict))

        setattr(SignificanceMethodTest, f"test_{method}_{function}", meth_test)


class CombineFarsTest(unittest.TestCase):
    def test_nlouder_floor_suppressed_only_for_shorter_other_combo(self):
        bg_time = {"H1": 10.0, "L1": 12.0, "H1L1": 10000.0}
        sig_dict = {
            "H1": {"method": "n_louder"},
            "L1": {"method": "n_louder"},
            "H1L1": {"method": "trigger_fit"},
        }
        in_combo_time = {
            "H1": np.array([1, 1, 1, 1], dtype=float),
            "L1": np.array([1, 1, 0, 1], dtype=float),
            "H1L1": np.array([1, 1, 0, 0], dtype=float),
        }
        # Event 0: H1L1 with n_louder=0 in H1 & L1 -> both 1DET floors suppressed
        # Event 1: H1L1 with H1 n_louder=2 (3/10) & L1 n_louder=0 -> keep H1, drop L1
        # Event 2: H1-only with H1 n_louder=0 -> keep H1 own floor (1/10)
        # Event 3: L1-only during H1 open time (L1 T_bg 12 > H1 T_bg 10) -> drop H1 floor
        far_by_combo = {
            "H1": np.array([1.0 / 10.0, 3.0 / 10.0, 1.0 / 10.0, 1.0 / 10.0]),
            "L1": np.array([1.0 / 12.0, 1.0 / 12.0, 1.0 / 12.0, 1.0 / 12.0]),
            "H1L1": np.array([1e-4, 5e-2, 1e-4, 1e-4]),
        }
        coinc_type = np.array([b"H1L1", b"H1L1", b"H1", b"L1"])

        combined = significance.combine_fars(
            far_by_combo,
            in_combo_time,
            coinc_type,
            bg_time,
            sig_dict,
            combos=["H1", "L1", "H1L1"],
        )
        expected = np.array([1e-4, 3.0 / 10.0 + 5e-2, 1.0 / 10.0, 1.0 / 12.0])
        np.testing.assert_allclose(combined, expected, rtol=1e-12, atol=0.0)

    def test_combine_fars_str_and_empty_inputs(self):
        bg_time = {"H1": 10.0, "H1L1": 1000.0}
        sig_dict = {"H1": {"method": "n_louder"}, "H1L1": {"method": "n_louder"}}
        combined_str = significance.combine_fars(
            {"H1": np.array([1.0 / 10.0]), "H1L1": np.array([1.0 / 1000.0])},
            {"H1": np.array([1.0]), "H1L1": np.array([1.0])},
            np.array(["H1L1"]),
            bg_time,
            sig_dict,
        )
        np.testing.assert_allclose(combined_str, [1.0 / 1000.0], rtol=1e-12)

        combined_empty = significance.combine_fars(
            {"H1": np.array([]), "H1L1": np.array([])},
            {"H1": np.array([]), "H1L1": np.array([])},
            np.array([], dtype="S4"),
            bg_time,
            sig_dict,
        )
        self.assertEqual(len(combined_empty), 0)

    def test_inclusive_foreground_in_shorter_combo_suppressed_by_bg_only(self):
        bg_time = {"L1": 12.0, "H1L1": 1000.0}
        bg_time_exc = {"L1": 11.0, "H1L1": 990.0}
        sig_dict = {"L1": {"method": "n_louder"}, "H1L1": {"method": "trigger_fit"}}
        in_combo_time = {"L1": np.array([1.0, 1.0, 1.0]), "H1L1": np.array([1.0, 1.0, 0.0])}
        # Event 0: loud H1L1 event above L1 bg_exc, but inclusive L1 sees 1 louder fg event (2/12).
        # Event 1: quieter H1L1 event inside L1 bg_exc (bg_only_far = 3/11 > 1/11) -> stays combined.
        # Event 2: L1-only event above L1 bg_exc -> keeps its own L1 FAR (2/12).
        far_inc = {
            "L1": np.array([2.0 / 12.0, 4.0 / 12.0, 2.0 / 12.0]),
            "H1L1": np.array([1e-4, 5e-2, 1e-4]),
        }
        far_exc = {
            "L1": np.array([1.0 / 11.0, 3.0 / 11.0, 1.0 / 11.0]),
            "H1L1": np.array([1e-4, 5e-2, 1e-4]),
        }
        coinc_type = np.array([b"H1L1", b"H1L1", b"L1"])
        combined = significance.combine_fars(
            far_inc,
            in_combo_time,
            coinc_type,
            bg_time,
            sig_dict,
            combos=["L1", "H1L1"],
            background_far_by_combo=far_exc,
            background_time_only_by_combo=bg_time_exc,
        )
        expected = np.array([1e-4, 4.0 / 12.0 + 5e-2, 2.0 / 12.0])
        np.testing.assert_allclose(combined, expected, rtol=1e-12, atol=0.0)

    def test_limit_ifar_cap_does_not_clamp_longer_combo(self):
        far_cap_1yr = conv.sec_to_year(1.0)
        far_cap_10kyr = conv.sec_to_year(1.0 / 10000.0)
        bg_time = {"H1": 100.0, "H1L1": 10000.0}
        sig_dict = {
            "H1": {"method": "trigger_fit", "far_limit": far_cap_1yr},
            "H1L1": {"method": "trigger_fit", "far_limit": far_cap_10kyr},
        }
        in_combo_time = {
            "H1": np.array([1.0, 1.0, 1.0, 1.0]),
            "H1L1": np.array([1.0, 1.0, 1.0, 0.0]),
        }
        # Event 0: loud H1L1 where H1 was capped at far_limit (1 yr) -> drop H1 cap
        # Event 1: H1L1 with H1 genuinely noisy (> far_limit) -> preserve trials factor
        # Event 2: H1L1 with H1 uncapped (< far_limit) -> preserve trials factor
        # Event 3: H1-only capped at far_limit -> keep H1's own limit-ifar cap
        far_by_combo = {
            "H1": np.array([far_cap_1yr, 1e-5, 2e-10, far_cap_1yr]),
            "H1L1": np.array([1e-10, 1e-6, 1e-10, 1e-10]),
        }
        coinc_type = np.array([b"H1L1", b"H1L1", b"H1L1", b"H1"])
        combined = significance.combine_fars(
            far_by_combo,
            in_combo_time,
            coinc_type,
            bg_time,
            sig_dict,
            combos=["H1", "H1L1"],
        )
        expected = np.array([1e-10, 1e-5 + 1e-6, 3e-10, far_cap_1yr])
        np.testing.assert_allclose(combined, expected, rtol=1e-12, atol=0.0)

    def test_exclusive_combos_isolates_overlapping_live_time(self):
        bg_time = {"H1": 50.0, "L1": 60.0, "H1L1": 10000.0, "H1L1V1": 10000.0}
        sig_dict = {
            "H1": {"method": "trigger_fit", "far_limit": 0.0},
            "L1": {"method": "trigger_fit", "far_limit": 0.0},
            "H1L1": {"method": "trigger_fit", "far_limit": 0.0},
            "H1L1V1": {"method": "trigger_fit", "far_limit": 0.0},
        }
        # H1/L1 live time overlaps 2DET/3DET, while H1L1 and H1L1V1 overlap each other
        in_combo_time = {
            "H1": np.array([1.0, 1.0, 1.0, 0.0]),
            "L1": np.array([1.0, 1.0, 0.0, 1.0]),
            "H1L1": np.array([1.0, 1.0, 0.0, 0.0]),
            "H1L1V1": np.array([0.0, 1.0, 0.0, 0.0]),
        }
        far_by_combo = {
            "H1": np.array([1e-4, 1e-4, 2e-7, 1e-4]),
            "L1": np.array([2e-4, 2e-4, 1e-4, 3e-7]),
            "H1L1": np.array([1e-8, 2e-8, 1e-10, 1e-10]),
            "H1L1V1": np.array([1e-10, 3e-8, 1e-10, 1e-10]),
        }
        coinc_type = np.array([b"H1L1", b"H1L1V1", b"H1", b"L1"])
        combined = significance.combine_fars(
            far_by_combo,
            in_combo_time,
            coinc_type,
            bg_time,
            sig_dict,
            combos=["H1", "L1", "H1L1", "H1L1V1"],
            exclusive_combos=["H1", "L1"],
        )
        expected = np.array([1e-8, 2e-8 + 3e-8, 2e-7, 3e-7])
        np.testing.assert_allclose(combined, expected, rtol=1e-12, atol=0.0)

    def test_select_loudest_ifar_index_tiebreaks_on_stat(self):
        ifar_vals = np.array([10000.0, 50.0, 10000.0, 10000.0])
        stat_vals = np.array([24.8, 30.0, 60.5, 48.2])
        self.assertEqual(
            significance.select_loudest_ifar_index(ifar_vals, stat_values=stat_vals),
            2,
        )
        self.assertEqual(significance.select_loudest_ifar_index(ifar_vals), 0)
        with self.assertRaises(ValueError):
            significance.select_loudest_ifar_index(np.array([]), np.array([]))


# create and populate unittest's test suite
suite = unittest.TestSuite()
test_loader = unittest.TestLoader()
suite.addTest(test_loader.loadTestsFromTestCase(SignificanceMethodTest))
suite.addTest(test_loader.loadTestsFromTestCase(SignificanceParserTest))
suite.addTest(test_loader.loadTestsFromTestCase(CombineFarsTest))

if __name__ == "__main__":
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
