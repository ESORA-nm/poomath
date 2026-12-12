class Polynome :
    """Polynome a coefficient reels de degre n"""
    def __init__(self,coefficients):
        c = list(coefficients)
        while len(c) > 1 and c[-1] == 0 :
            c.pop()
        self.coefficients = c or [0]
        
    @property
    def degre(self):
        return len(self.coefficients)-1
    
    def __call__(self, x) :
        """implementation de HORNER"""
        resultat = 0
        for a in reversed(self.coefficients) :
            resultat = resultat * x + a
        return resultat
    
    def __add__(self,autre) :
        autre = _en_polynome(autre)
        n = max(len(self.coefficients), len(autre.coefficients))
        a = self.coefficients + [0]*(n - len(self.coefficients))
        b = autre.coefficients + [0]*(n - len(autre.coefficients))
        return Polynome(v+u for v,u in zip(a,b))
    
    __radd__ = __add__ 
    
    def __neg__(self) :
        return Polynome(-v for v in self.coefficients)
    
    def __sub__(self,autre) :
        return self + (-_en_polynome(autre))
    
    def __mul__(self,autre) :
        autre = _en_polynome(autre)
        res = [0]*(self.degre + autre.degre + 1)
        for i,a in enumerate(self.coefficients):
            for j,b in enumerate(autre.coefficients):
                res[i+j] +=a*b                
        return Polynome(res)
    
    __rmul__= __mul__ 
    
    
    def derive(self):
        return Polynome([i*a for i,a in enumerate(self.coefficients)][1:] or [0])
    
    
    def primitive(self) :
        return Polynome([0] + [a/(i+1) for i,a in enumerate(self.coefficients)])
        
    
    def __eq__(self,autre) :
        return self.coefficients == _en_polynome(autre).coefficients
    
    
    def __repr__(self) :
        termes =[]
        for i,a in enumerate(self.coefficients) :
            if a==0 and self.degre > 0:
                continue
            termes.append(f"{a}" if i == 0 else f"{a}*x" if i == 1 else f"{a}*x^{i}")
            
        return "+".join(reversed(termes))
    
    
def _en_polynome(v) :
    return v if isinstance(v,Polynome) else Polynome([v])