# small checks on the functions every result rests on
# two of the bugs found in December 2026 would have failed one of these: missing scores
# ranked above every real one, and the first species' branch set to zero when the tree
# was rooted
#
# usage, from the top of the repository:
#   python -m unittest discover -s tests -v

import importlib
import itertools
import math
import os
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# the scripts folder has to be on the path before the helpers can be imported
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
import lib_kcsc as lib


def tree_from(newick):
    with tempfile.NamedTemporaryFile("w", suffix=".tree", delete=False) as fh:
        fh.write(newick)
    try:
        return lib.read_tree_newick(fh.name)
    finally:
        os.remove(fh.name)


def pairwise_auroc(y, s):
    # the definition itself, every positive against every negative, a tie counts a half
    pos = [b for a, b in zip(y, s) if a == 1]
    neg = [b for a, b in zip(y, s) if a == 0]
    won = sum(1.0 if p > n else 0.5 if p == n else 0.0 for p, n in itertools.product(pos, neg))
    return won / (len(pos) * len(neg))


class Measures(unittest.TestCase):
    def test_auroc_simple_cases(self):
        self.assertEqual(lib.auroc([0, 0, 1, 1], [0.1, 0.2, 0.8, 0.9]), 1.0)
        self.assertEqual(lib.auroc([0, 0, 1, 1], [0.9, 0.8, 0.2, 0.1]), 0.0)
        self.assertEqual(lib.auroc([0, 1], [0.5, 0.5]), 0.5)

    def test_auroc_matches_the_definition_with_ties(self):
        rng = np.random.default_rng(1)
        for _ in range(20):
            y = rng.integers(0, 2, 40)
            if y.sum() in (0, len(y)):
                continue
            s = rng.integers(0, 6, 40).astype(float)
            self.assertAlmostEqual(lib.auroc(y, s), pairwise_auroc(y, s))

    def test_missing_scores_are_left_out(self):
        y = np.array([0, 0, 1, 1, 0])
        s = np.array([0.1, 0.2, 0.8, 0.9, np.nan])
        self.assertEqual(lib.auroc(y, s), lib.auroc(y[:4], s[:4]))
        self.assertEqual(lib.pr_auc(y, s), lib.pr_auc(y[:4], s[:4]))

    def test_mcc(self):
        self.assertEqual(lib.mcc([0, 1, 0, 1], [0, 1, 0, 1]), 1.0)
        self.assertEqual(lib.mcc([0, 1, 0, 1], [1, 0, 1, 0]), -1.0)
        self.assertEqual(lib.mcc([0, 1, 0, 1], [1, 1, 1, 1]), 0.0)


class Residues(unittest.TestCase):
    def test_grantham(self):
        # the published distance from aspartate to lysine is 101
        self.assertEqual(round(lib.grantham("D", "K")), 101)
        self.assertEqual(lib.grantham("D", "K"), lib.grantham("K", "D"))
        self.assertEqual(lib.grantham("A", "A"), 0.0)

    def test_commonest_breaks_ties_the_same_way_every_time(self):
        self.assertEqual(lib.commonest(["b", "a", "a", "b"]), "a")
        self.assertEqual(lib.commonest(["c", "b", "c"]), "c")


class Trees(unittest.TestCase):
    def test_clade_root_state_weights_by_branch_length(self):
        # A at 0 on a branch of 1 and B at 4 on a branch of 3 meet at 1.0
        tree = tree_from("((A:1,B:3):1,C:1);")
        self.assertAlmostEqual(lib.clade_root_state(tree, {"A": 0.0, "B": 4.0}), 1.0)

    def test_genus_root_is_one_number_for_the_genus(self):
        tree = tree_from("(((G_a:1,G_b:1):1,G_c:2):1,H_a:3);")
        medians = {"G_a": 50.0, "G_b": 50.0, "G_c": 50.0, "H_a": 160.0}
        _whole, root = lib.ancestral_lengths(tree, medians)
        self.assertEqual(len({round(root[k], 9) for k in ("G_a", "G_b", "G_c")}), 1)
        self.assertAlmostEqual(root["G_a"], 50.0)

    def test_genus_root_without_self_leaves_the_species_out(self):
        tree = tree_from("(((G_a:1,G_b:1):1,G_c:2):1,H_a:3);")
        medians = {"G_a": 60.0, "G_b": 50.0, "G_c": 50.0, "H_a": 160.0}
        left_out = lib.genus_root_without_self(tree, medians)
        self.assertAlmostEqual(left_out["G_a"], 50.0)
        self.assertGreater(lib.ancestral_lengths(tree, medians)[1]["G_a"], 50.0)

    def test_rooting_keeps_every_branch_length(self):
        newick = "(First_sp:0.25,(B_sp:0.5,(Mucor_x:1.0,Mucor_y:1.5):0.75):0.5,C_sp:0.3);"
        import dendropy

        with tempfile.TemporaryDirectory() as d:
            src, dst = os.path.join(d, "in.tree"), os.path.join(d, "out.tree")
            with open(src, "w") as fh:
                fh.write(newick)
            lib.root_newick(src, dst, lambda name: name.startswith("Mucor"))
            before = dendropy.Tree.get(path=src, schema="newick", preserve_underscores=True)
            after = dendropy.Tree.get(path=dst, schema="newick", preserve_underscores=True)
            self.assertAlmostEqual(before.length(), after.length())
            first = [leaf.edge.length for leaf in after.leaf_node_iter()
                     if leaf.taxon.label == "First_sp"][0]
            self.assertAlmostEqual(first, 0.25)
            # the outgroup hangs on its own from the root
            sides = [{leaf.taxon.label for leaf in ch.leaf_iter()} for ch in after.seed_node.child_nodes()]
            self.assertIn({"Mucor_x", "Mucor_y"}, sides)

    def test_rotation_keeps_sister_species_together(self):
        tree = tree_from("((A:1,B:1):1,(C:1,(D:1,E:1):1):1);")
        rng = np.random.default_rng(3)
        for _ in range(50):
            order = lib.rotated_tip_order(tree, rng)
            self.assertEqual(sorted(order), ["A", "B", "C", "D", "E"])
            self.assertEqual(abs(order.index("A") - order.index("B")), 1)
            self.assertEqual(abs(order.index("D") - order.index("E")), 1)

    def test_discrete_root_does_not_fall_between_regimes(self):
        # three species of genus L near 90 bp and one at 160, its sister genera at 160
        tree = tree_from("(((L_a:0.1,L_b:0.1):0.3,(L_c:0.1,L_d:0.3):0.1):0.2,"
                         "((K_a:0.1,K_b:0.1):0.2,E_a:0.3):0.2);")
        medians = {"L_a": 90, "L_b": 92, "L_c": 160, "L_d": 90, "K_a": 160, "K_b": 162, "E_a": 165}
        roots, rate, loglik = lib.discrete_genus_roots(tree, medians, jumps=True)
        self.assertGreater(rate, 0)
        self.assertTrue(math.isfinite(loglik))
        self.assertEqual(roots["K"][0], 160.0)
        # a class the data hold, not one half way between them
        self.assertIn(roots["L"][0], (90.0, 160.0))


class Labels(unittest.TestCase):
    def test_length_classes_split_at_eight_bp(self):
        step03 = importlib.import_module("03_interface_and_frozen_model")
        self.assertEqual(len(step03.length_classes([50, 51, 52, 61, 62])), 2)
        self.assertEqual(len(step03.length_classes([50, 57])), 1)
        self.assertEqual(len(step03.length_classes([50, 58])), 2)


if __name__ == "__main__":
    unittest.main()
