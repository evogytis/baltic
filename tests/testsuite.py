import unittest

import baltic as bt

class test_parsers(unittest.TestCase):
    
    def test_beast1_traits(self):
        print('Testing BEAST v1 trait parsing')

        ll = bt.load_nexus('./tests/data/miniFluB.mcc.tree', tipRegex='_([0-9-]+)', treeType='time')

        ll.traverse_tree()
        print('Test if branches have correct number of traits')
        assert len(ll.root.traits)==77
        print('Root has correct number of traits')

        for k in ll.Objects:
            if k.is_node() and k!=ll.root:
                assert len(k.traits) in [77,74,71,41]
            elif k.is_leaf():
                assert len(k.traits) in [76,73,70]

        print('Branches have correct number of traits')

    def test_beast2_traits(self):
        print('Testing BEAST v2 trait parsing')
        ll = bt.load_nexus('./tests/data/MERS.mcc.tree', treeType='time')

        ll.traverse_tree()
        print('Test if branches have correct number of traits')
        assert len(ll.root.traits)==10
        print('Root has correct number of traits')

        for k in ll.Objects:
            if k.is_node() and k!=ll.root:
                assert len(k.traits)==13
            elif k.is_leaf():
                assert len(k.traits) in [9,12]

        print('Branches have correct number of traits')

    def test_newick(self):

        tree = bt.load_newick('./tests/data/zika.nwk', treeType='divergence')
        expected_num_nodes = 564
        assert len(tree.Objects) == expected_num_nodes, 'Newick tree does not contain correct number of nodes. Expected: {}. Observed: {}'.format(expected_num_nodes, len(tree.Objects))
        max_height = round(max([i.height for i in tree.Objects]), 4)
        expected_height = 0.0058
        assert max_height == expected_height, 'Newick tree height is not correct. Expected: {}. Observed: {}'.format(expected_height, max_height)

    def test_nexus(self):
        # TreeTime exports this file with an inline tree string but without the
        # BEAST-style ``tree NAME =`` line that ``load_nexus`` expects.
        tree = bt.load_newick('./tests/data/2020-04-13_treetime/divergence_tree.nexus', treeType='divergence')
        tree.treeStats()
        pass

class test_partial_branch_lengths(unittest.TestCase):
    """make_tree warns, with counts, when only some branches have lengths."""

    LOGGER = 'baltic'  ## baltic.py binds its logger to "baltic", not "baltic.baltic"

    def _warnings(self, newick):
        """Parse newick and return (tree, list of WARNING messages from the parser)."""
        with self.assertLogs(self.LOGGER, level='WARNING') as cm:
            tree = bt.make_tree(newick, treeType='time')
            ## assertLogs fails if nothing is logged, so emit a sentinel to allow "no warnings" cases
            import logging
            logging.getLogger(self.LOGGER).warning('sentinel')
        return tree, [m for m in cm.output if 'sentinel' not in m]

    def test_plain_newick_missing_tip_length(self):
        tree, warns = self._warnings('((A:1,B):1,C:2);')
        assert len(warns) == 1 and 'Partial branch lengths: 1 of 4' in warns[0], warns
        b = [k for k in tree.get_external() if k.name == 'B'][0]
        assert b.length == 0.0

    def test_beast_annotations_missing_tip_length(self):
        _, warns = self._warnings('((A[&rate=1.5]:1.0,B[&rate=1.2])[&posterior=0.9]:0.5,C[&rate=0.8]:1.5)[&posterior=1.0];')
        assert len(warns) == 1 and 'Partial branch lengths: 1 of 4' in warns[0], warns

    def test_beast_annotations_missing_internal_length(self):
        _, warns = self._warnings('((A[&rate=1.5]:1.0,B[&rate=1.2]:1.0)[&posterior=0.9],C[&rate=0.8]:1.5)[&posterior=1.0];')
        assert len(warns) == 1 and 'Partial branch lengths: 1 of 4' in warns[0], warns

    def test_beast_integer_tips_missing_length(self):
        _, warns = self._warnings('((1[&rate=1.5]:1.0,2[&rate=1.2])[&posterior=0.9]:0.5,3[&rate=0.8]:1.5)[&posterior=1.0];')
        assert len(warns) == 1 and 'Partial branch lengths: 1 of 4' in warns[0], warns

    def test_beast_annotations_all_lengths_no_warning(self):
        _, warns = self._warnings('((A[&rate=1.5]:1.0,B[&rate=1.2]:1.0)[&posterior=0.9]:0.5,C[&rate=0.8]:1.5)[&posterior=1.0];')
        assert warns == [], warns

    def test_explicit_zero_length_not_counted_missing(self):
        _, warns = self._warnings('((A[&rate=1.5]:0.0,B[&rate=1.2]:1.0)[&posterior=0.9]:0.5,C[&rate=0.8]:1.5)[&posterior=1.0];')
        assert warns == [], warns

    def test_no_lengths_uses_rewrite_not_partial_warning(self):
        _, warns = self._warnings('((A[&rate=1.5],B[&rate=1.2])[&posterior=0.9],C[&rate=0.8])[&posterior=1.0];')
        assert len(warns) == 1 and 'All branch lengths 0.0' in warns[0], warns

    def test_committed_beast_fixtures_no_warning(self):
        import logging
        for path, kw in [('./tests/data/miniFluB.mcc.tree', {'tipRegex': '_([0-9-]+)'}),
                         ('./tests/data/MERS.mcc.tree', {})]:
            with self.assertLogs('baltic', level='WARNING') as cm:
                logging.getLogger('baltic').warning('sentinel')
                bt.load_nexus(path, treeType='time', **kw)
            real = [m for m in cm.output if 'sentinel' not in m]
            assert real == [], (path, real)

if __name__ == '__main__':
    unittest.main()
