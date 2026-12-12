import math 
import unittest
from poomath import *



class Tests(unittest.TestCase):
   
    def test_matrice(self):
        A = Matrice([[2, 1], [5, 3]])
        self.assertEqual(A.determinant(), 1)
        self.assertEqual(A.resoudre([1, 2]), [1, -1])
        self.assertEqual(A * A.inverse(), Matrice.identite(2))
        with self.assertRaises(ValueError):
            Matrice([[1, 2], [2, 4]]).inverse()
            

    def test_polynome(self):
        p = Polynome([1, 2, 3])              
        self.assertEqual(p(2), 17)
        self.assertEqual(p.derive(), Polynome([2, 6]))
        self.assertEqual((p * Polynome([1, 1])).coefficients, [1, 3, 5, 3])
        self.assertEqual(p - p, Polynome([0]))


    


if __name__ == "__main__":
    unittest.main()
