"""Check shift direction, product coordinates, Table 1 and repository file layout."""

from pathlib import Path
import sys
import tempfile
import unittest

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import generate_qldpc as qldpc


class QldpcGeneratorTest(unittest.TestCase):
    def test_paper_shift_direction(self):
        # P e_0=e_1: column zero has its 1 in row one.
        self.assertEqual(qldpc.circulant(4, (1,)).rows, [8, 1, 2, 4])
        a = qldpc.circulant(7, (0, 2, 5))
        self.assertEqual([row & 1 for row in a.rows], [1, 0, 1, 0, 0, 1, 0])
        self.assertEqual(qldpc.transpose(a), qldpc.circulant(7, (0, -2, -5)))
        self.assertEqual(qldpc.circulant(4, (1, 5)).rows, [0] * 4)

    def test_polynomial_blocks(self):
        matrix = qldpc.polynomial_matrix(3, [[(0, 2), ()], [(1,), (0, 1)]])
        self.assertEqual(matrix.cols, 6)
        self.assertEqual(matrix.rows, [3, 6, 5, 44, 25, 50])

    def test_hypergraph_product_coordinates(self):
        # Rectangular a=[1 1], b=[1 0 1; 0 1 1], Section 5.1 ordering.
        hx, hz = qldpc.hp(qldpc.Matrix([3], 2), qldpc.Matrix([5, 6], 3))
        self.assertEqual((hx.cols, hz.cols), (7, 7))
        self.assertEqual(hx.rows, [85, 106])
        self.assertEqual(hz.rows, [17, 34, 67, 20, 40, 76])
        self.assertTrue(all((x & z).bit_count() % 2 == 0 for x in hx.rows for z in hz.rows))

    def test_appendix_b_all_eleven(self):
        for name in qldpc.TABLE1:
            with self.subTest(code=name):
                hx, hz = qldpc.build_code(name)
                qldpc.verify(name, hx, hz)

    def test_saved_stabilizers_keep_redundant_rows(self):
        hx, hz = qldpc.build_code("A3")
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            qldpc.save_stabilizers(path, hx, hz)
            for filename, expected in (("hx.txt", hx.rows + [0] * 24),
                                       ("hz.txt", [0] * 24 + hz.rows)):
                lines = (path / filename).read_text().splitlines()
                self.assertEqual(lines[0], "48 48")
                self.assertEqual(len(lines), 49)
                rows = []
                for line in lines[1:]:
                    tokens = line.split()
                    self.assertEqual(len(tokens), 48)
                    self.assertTrue(set(tokens) <= {"0", "1"})
                    rows.append(sum(int(bit) << j for j, bit in enumerate(tokens)))
                self.assertEqual(rows, expected)
                self.assertEqual(qldpc.gf2_rank(qldpc.Matrix(rows, 48)), 21)


if __name__ == "__main__":
    unittest.main()
