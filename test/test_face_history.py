import unittest

from check_face_history import contributions


class FaceContributions(unittest.TestCase):
    def test_additive(self):
        result = contributions([15-i+2*j+4*k for k in (0,1) for j in (0,1) for i in (0,1)])
        for key, expected in (("inner",-1),("outer",2),("rest",4)):
            for suffix in ("","_min","_max"):
                self.assertEqual(result[key+suffix],expected)

    def test_interaction(self):
        # Pair and triple interactions split equally among the inputs involved.
        result = contributions([0,0,0,8,0,0,0,14])
        self.assertEqual((result["inner"],result["outer"],result["rest"]),(6,6,2))
        self.assertEqual((result["outer_min"],result["outer_max"]),(0,14))
        for powers in ([0]*7, [0]*7+[float("nan")]):
            with self.assertRaises(ValueError):
                contributions(powers)


if __name__=="__main__":
    unittest.main()
