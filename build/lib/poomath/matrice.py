from fractions import Fraction


class MatriceSinguliere(ValueError):
    """Levée quand une matrice n'est pas inversible."""


class Matrice:
    def __init__(self, lignes):
        lignes = [[Fraction(a) for a in l] for l in lignes]
        if not lignes or not lignes[0]:
            raise ValueError("Matrice vide")
        if len({len(l) for l in lignes}) != 1:
            raise ValueError("Les lignes doivent avoir la même longueur")
        self.lignes = lignes

    @property
    def dimensions(self):
        return len(self.lignes), len(self.lignes[0])

    def identite(n):
        return Matrice([[1 if i == j else 0 for j in range(n)] for i in range(n)])

    def transpose(self):
        return Matrice(zip(*self.lignes))

    def __add__(self, autre):
        if self.dimensions != autre.dimensions:
            raise ValueError("Dimensions incompatibles pour la somme")
        return Matrice([[a + b for a, b in zip(l1, l2)]
                        for l1, l2 in zip(self.lignes, autre.lignes)])

    def __mul__(self, autre):
        if isinstance(autre, Matrice):
            return self @ autre
        k = Fraction(autre)
        return Matrice([[k * a for a in l] for l in self.lignes])

    __rmul__ = __mul__

    def __matmul__(self, autre):
        n, m = self.dimensions
        m2, p = autre.dimensions
        if m != m2:
            raise ValueError("Dimensions incompatibles pour le produit")
        return Matrice([[sum(self.lignes[i][k] * autre.lignes[k][j]
                             for k in range(m))
                         for j in range(p)] for i in range(n)])

    def __eq__(self, autre):
        return isinstance(autre, Matrice) and self.lignes == autre.lignes

   
    # 3. Gauss-Jordan avec pivot partiel
    def _gauss_jordan(self, droite):
        n, m = self.dimensions
        if n != m:
            raise ValueError("Matrice non carrée")
        M = [l[:] + r[:] for l, r in zip(self.lignes, droite)]
        det = Fraction(1)
        for col in range(n):
            pivot = max(range(col, n), key=lambda i: abs(M[i][col]))
            if M[pivot][col] == 0:
                raise MatriceSinguliere("Matrice singulière")
            if pivot != col:
                M[col], M[pivot] = M[pivot], M[col]
                det = -det
            p = M[col][col]
            det *= p
            M[col] = [x / p for x in M[col]]
            for i in range(n):
                if i != col and M[i][col] != 0:
                    f = M[i][col]
                    M[i] = [x - f * y for x, y in zip(M[i], M[col])]
        return [l[n:] for l in M], det

    def determinant(self):
        n = self.dimensions[0]
        try:
            return self._gauss_jordan([[] for _ in range(n)])[1]
        except MatriceSinguliere:
            return Fraction(0)

    def resoudre(self, b):
        n = self.dimensions[0]
        if len(b) != n:
            raise ValueError("Le second membre doit avoir n composantes")
        droite, _ = self._gauss_jordan([[Fraction(v)] for v in b])
        return [l[0] for l in droite]

    def inverse(self):
        n = self.dimensions[0]
        identite = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
        droite, _ = self._gauss_jordan(identite)
        return Matrice(droite)

    def __repr__(self):
        return f"Matrice({[[str(a) for a in l] for l in self.lignes]})"

    def __str__(self):
        return "\n".join("[ " + "  ".join(str(a) for a in l) + " ]"
                         for l in self.lignes)

