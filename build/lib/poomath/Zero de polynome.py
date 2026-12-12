# solveurs.py
"""Résolution numérique de f(x) = 0 avec une interface commune."""

from abc import ABC, abstractmethod


class ErreurSolveur(Exception):
    """Exception de base pour les solveurs."""


class IntervalleInvalide(ErreurSolveur):
    """Intervalle invalide pour la méthode de bissection."""


class DeriveeNulle(ErreurSolveur):
    """Dérivée nulle ou dénominateur nul dans une méthode."""


class ConvergenceNonAtteinte(ErreurSolveur):
    """La méthode n'a pas convergé dans le nombre maximal d'itérations."""


class Solveur(ABC):
    """
    Classe abstraite commune aux solveurs.

    Elle contient la boucle d'itération et le test d'arrêt.
    Les sous-classes ne définissent que l'initialisation et le passage
    d'une approximation à la suivante.
    """

    def __init__(self, f, tolerance=1e-10, max_iterations=100):
        if tolerance <= 0:
            raise ValueError("La tolérance doit être strictement positive.")
        if max_iterations <= 0:
            raise ValueError("Le nombre maximal d'itérations doit être positif.")

        self.f = f
        self.tolerance = tolerance
        self.max_iterations = max_iterations
        self.historique = []

    def resoudre(self, *args):
        """
        Résout f(x) = 0.

        Les arguments dépendent de la méthode :
        - Bissection : a, b
        - Newton : x0
        - Secante : x0, x1
        """
        self.historique = []
        self._initialiser(*args)

        for _ in range(self.max_iterations):
            if self._critere_arret():
                return self.historique[-1]
            self.historique.append(self._prochain())

        if self._critere_arret():
            return self.historique[-1]

        raise ConvergenceNonAtteinte(
            f"Convergence non atteinte après {self.max_iterations} itérations."
        )

    def _critere_arret(self):
        """Critère d'arrêt commun à toutes les méthodes."""
        if not self.historique:
            return False

        x = self.historique[-1]

        if abs(self.f(x)) <= self.tolerance:
            return True

        if len(self.historique) >= 2:
            if abs(self.historique[-1] - self.historique[-2]) <= self.tolerance:
                return True

        return False

    @abstractmethod
    def _initialiser(self, *args):
        """Initialise l'historique et les paramètres de la méthode."""

    @abstractmethod
    def _prochain(self):
        """Calcule et retourne la prochaine approximation."""


class Bissection(Solveur):
    """Méthode de bissection sur un intervalle [a, b]."""

    def _initialiser(self, a, b):
        """Valide l'intervalle et initialise le milieu."""
        if a >= b:
            raise IntervalleInvalide("On doit avoir a < b.")

        fa = self.f(a)
        fb = self.f(b)

        if fa * fb > 0:
            raise IntervalleInvalide(
                "L'intervalle est invalide : f(a) et f(b) doivent être de signes opposés."
            )

        self.a = float(a)
        self.b = float(b)

        if abs(fa) <= self.tolerance:
            self.historique.append(self.a)
        elif abs(fb) <= self.tolerance:
            self.historique.append(self.b)
        else:
            self.historique.append((self.a + self.b) / 2.0)

    def _prochain(self):
        """Effectue une itération de bissection."""
        m = self.historique[-1]
        fm = self.f(m)

        if abs(fm) <= self.tolerance:
            return m

        fa = self.f(self.a)

        if fa * fm <= 0:
            self.b = m
        else:
            self.a = m

        return (self.a + self.b) / 2.0


class Newton(Solveur):
    """Méthode de Newton-Raphson."""

    def __init__(self, f, derivee, tolerance=1e-10, max_iterations=100):
        super().__init__(f, tolerance, max_iterations)
        self.derivee = derivee

    def _initialiser(self, x0):
        """Initialise la méthode avec le point de départ x0."""
        self.historique.append(float(x0))

    def _prochain(self):
        """Effectue une itération de Newton."""
        x = self.historique[-1]
        fx = self.f(x)
        dfx = self.derivee(x)

        if abs(dfx) <= 1e-15:
            raise DeriveeNulle(
                "La dérivée s'annule : la méthode de Newton ne peut pas continuer."
            )

        return x - fx / dfx


class Secante(Solveur):
    """Méthode de la sécante."""

    def _initialiser(self, x0, x1):
        """Initialise la méthode avec deux points de départ distincts."""
        if x0 == x1:
            raise ValueError("Les deux points de départ doivent être distincts.")

        f0 = self.f(x0)
        f1 = self.f(x1)

        if abs(f0) <= self.tolerance:
            self.historique.append(float(x0))
        elif abs(f1) <= self.tolerance:
            self.historique.append(float(x1))
        else:
            self.historique.extend([float(x0), float(x1)])

    def _prochain(self):
        """Effectue une itération de la méthode de la sécante."""
        x0, x1 = self.historique[-2], self.historique[-1]
        f0, f1 = self.f(x0), self.f(x1)

        denominateur = f1 - f0

        if abs(denominateur) <= 1e-15:
            raise DeriveeNulle(
                "Dénominateur nul dans la méthode de la sécante."
            )

        return x1 - f1 * (x1 - x0) / denominateur
