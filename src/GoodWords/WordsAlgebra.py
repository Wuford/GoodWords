#25-12-9

"""Core symbolic computation for the quantized enveloping algebra ``U_q(g)``.

Implements words over root indices, their formal linear combinations
("sentences"), Lyndon factorization, q-integers / q-binomial coefficients,
and reduction of word expressions by the Serre relations of a complex simple
Lie algebra (types A--G).  Coefficients are simplified with sympy.
"""

import sympy as sp
from typing import List, Dict, Tuple

q = sp.symbols("q")

class Word(tuple):
    def __new__(cls, iterable=()):
        return super().__new__(cls, iterable)
    
    def __mul__(self, other):
        # mulitiplication of words
        if isinstance(other, Word):
            return Word(tuple(self) + tuple(other))
        elif isinstance(other, Sentence):
            return other.__rmul__(self)
        else:
            raise TypeError("A word multiplicating an non-word element!")
    
    def __getitem__(self, key):
        result = super().__getitem__(key)
        if isinstance(key, slice):
            return Word(result)
        return result
    
    def vstr(self):
        if not self:
            return ""
        return "".join(["v_{%d}"%(i) for i in self])
    
    def __str__(self):
        if not self:
            return ""
        return "w"+str(tuple(self))
    
    def __repr__(self):
        return self.__str__()
    
    def Lyndon_factorization(self):
        w = self
        n, i = len(w), 0
        index = [0]
        while i < n:
            j, k = i, i+1
            while (k<n and w[j] <= w[k]):
                j = (j+1 if w[j]==w[k] else i)
                k += 1
            while (i <= j):
                i += k-j
                index.append(i)
        return [w[index[i]:index[i+1]] for i in range(len(index)-1)]

class Sentence():
    def __init__(self, value = None):
        if (value == None):
            self.value = {Word():0}
        else:
            self.value = value
    
    def get(self):
        #give a copy of self.value
        temp = {}
        for a, b in self.value.items():
            if b:
                temp[a] = b
        return temp

    def __add__(self, other):
        temp = self.get()
        
        for w in other.value:
            if w not in temp:
                temp[w] = other.value[w]
            else:
                if temp[w]+other.value[w]:
                    temp[w] = sp.simplify(temp[w] + other.value[w])
                else:
                    del temp[w]
        if not temp:
            temp = {Word():0}
        return Sentence(temp)
    
    def __sub__(self, other):
        temp = other.get()
        for a in temp:
            temp[a] *= -1
        return self.__add__(Sentence(temp))
    
    def __mul__(self, other):
        temp = {}
        if isinstance(other, Sentence):
            for a in self.value:
                for b in other.value:
                    if a*b not in temp:
                        temp[a*b] = self.value[a]*other.value[b]
                    else:
                        temp[a*b] += self.value[a]*other.value[b]
        elif isinstance(other, Word):
            return self*Sentence({other:1})
        elif isinstance(other, sp.Basic) or isinstance(other, int):
            for a in self.value:
                temp[a]  = self.value[a]*other
        else:
            raise TypeError("I don't know what is that element multiplicating the Sentence.")
        
        nokey = []
        for k, v in temp.items():
            temp[k] = sp.simplify(v)
            if not temp[k]:
                nokey.append(k)
        for a in nokey:
            del temp[a]
        if not temp:
            temp = {Word(): 0}
        return Sentence(temp)
    
    def __rmul__(self, other):
        if isinstance(other, Sentence):
            return other*self
        elif isinstance(other, Word):
            return Sentence({other:1})*self
        else:
            return self*other
    
    def __eq__(self, other):
        if isinstance(other, Sentence):
            return self.value == other.value
        return False
    
    def __str__(self):
        s = ""
        k = sorted(self.value.keys())
        if not k[0]:
            s += str(self.value[k[0]])
        else:
            s += ("(%s)*"%(self.value[k[0]]) if self.value[k[0]] != 1 else "") + str(k[0])
        for a in k[1:]:
            s += (" + (%s)*"%(self.value[a]) if self.value[a] != 1 else " + ") + str(a)
        return s
    def __repr__(self):
        #return "Sentence:"+self.__str__()
        return self.__str__()
    
def q_num(m, t= q):
    #q_number for [m],  t for special cases q^i
    return (t**m - t**(-m))/(t-t**(-1))

def q_cmb(m, n, t = q):
    #q number for C_m^n, t for special cases q_i
    if (m == n or n == 0):
        return sp.S(1)
    elif (m > n):
        n = min(n, m-n)
        return q_num(m, t)/(q_num(n, t)*q_num(m-n, t))
    else:
        return 0

class qAlg(object):
    def __init__(self, LieType: str = "", CartanMatrix: List = []):
        self.LieType = LieType #type of complex simple Lie algebra,e.g., "A3"
        self.CartanMatrix = CartanMatrix
        self.splitiquantum = True
        self.check_before()
        self.relations = self.Serre_relations() #dict = {Word: Sentence}

    def check_before(self):
        if (not self.CartanMatrix):
            if (not self.LieType):
                raise ValueError("You should set a LieType or a CartanMatrix for this quantum algebra.")
            else:
                #set CartanMatrix according to the LieType, a_{ij} = \frac{2(\alpha_i, \alpha_j)}{(\alpha_i, \alpha_i)}
                n = int(self.LieType[1:])
                self.CartanMatrix = [[0 for i in range(n)] for j in range(n)]
                for i in range(n):
                    self.CartanMatrix[i][i] = 2
                    for j in [-1, 1]:
                        if (0 <= i+j < n):
                            self.CartanMatrix[i][i+j] = -1
                flag = True
                if self.LieType[0] == "B":
                    if (n < 2):
                        flag = False
                    else:
                        self.CartanMatrix[n-1][n-2] = -2
                elif self.LieType[0] == "C":
                    if (n < 2):
                        flag = False
                    else:
                        self.CartanMatrix[n-2][n-1] = -2
                elif self.LieType[0] == "D":
                    if (n < 4):
                        flag = False
                    else:
                        self.CartanMatrix[n-3][n-1] = -1
                        self.CartanMatrix[n-2][n-1] = 0
                        self.CartanMatrix[n-1][n-3] = -1
                        self.CartanMatrix[n-1][n-2] = 0
                elif self.LieType[0] == "E":
                    if (n not in [6, 7, 8]):
                        flag = False
                    else:
                        self.CartanMatrix[0][1], self.CartanMatrix[0][2] = 0, -1
                        self.CartanMatrix[1][0], self.CartanMatrix[1][2], self.CartanMatrix[1][3] = 0, 0, -1
                        self.CartanMatrix[2][0], self.CartanMatrix[2][1] = -1, 0
                        self.CartanMatrix[3][1] = -1
                elif self.LieType[0] == "F":
                    if (n != 4):
                        flag = False
                    else:
                        self.CartanMatrix[2][1] = -2
                elif self.LieType[0] == "G":
                    if (n != 2):
                        flag = False
                    else:
                        self.CartanMatrix[0][1] = -3
                if flag == False:
                    raise ValueError(self.LieType + " is not a valid type for a complex simple Lie algebra.")
                
        self.rank = len(self.CartanMatrix)
        self.v = [sp.symbols("v_%d"%(i)) for i in range(1, self.rank+1)]
        self.d = [1]*self.rank #d_i = (\alpha_i, \alpha_i)/2
        for i in range(self.rank-1):
            #algorithm special for d_i in complex simple Lie algebra
            if (self.CartanMatrix[i][i+1] != self.CartanMatrix[i+1][i]):
                a, b = -self.CartanMatrix[i][i+1], -self.CartanMatrix[i+1][i]
                if (a > b):
                    for j in range(i+1, self.rank):
                        self.d[j] = a
                else:
                    for j in range(0, i+1):
                        self.d[j] = b
                break
    
    def Serre_relations(self):
        #default serre relations for split i-quantum with \xi_i = q_i^{-1}
        relations = {}
        for i in range(1, self.rank+1):
            for j in range(1, self. rank+1):
                if (i == j):
                    continue
                a = self.CartanMatrix[i-1][j-1]
                LeftSide = []
                for k in range(2-a):
                    coef = (-1 if (k%2) else 1)*q_cmb(1-a, k, q**self.d[i-1])
                    word = Word(tuple([i]*(1-a-k) + [j] + [i]*k))
                    LeftSide.append((word, coef))
                RightSide = []
                if (a == -1):
                    RightSide.append((Word((j,)), 1))
                elif (a == -2):
                    RightSide.append((Word((i,j)), q_num(2, q**self.d[i-1])**2))
                    RightSide.append((Word((j,i)), -q_num(2, q**self.d[i-1])**2))
                elif (a == -3):
                    RightSide.append((Word((i, i, j)), q_num(3, q**self.d[i-1])**2+1))
                    RightSide.append((Word((j, i, i)), q_num(3, q**self.d[i-1])**2+1))
                    RightSide.append((Word((i, j, i)), 
                                      -q_num(2, q**self.d[i-1])*(q_num(2, q**self.d[i-1])*q_num(4, q**self.d[i-1]) + q**(2*self.d[i-1]) + q**(-2*self.d[i-1]))))
                    RightSide.append((Word((j,)), -q_num(3, q**self.d[i-1])**2))
                for it in LeftSide:
                    relations[it[0]] = Sentence(dict([(a[0], -a[1]/it[1]) for a in LeftSide if (it != a)] + [(a, b/it[1]) for a, b in RightSide]))
        return relations

    def change(self, expr: str):
        #change the expr by using realtions on ``<>'' term, e.g. w(1<112>1) = w(1)...w(1)
        expr = expr.translate(str.maketrans("", "", " \n\t\r")) #todo: improve the code after
        sign = {"+":1, "-":-1, "":1}
        coef, word, words = "", "", Sentence({Word():1})
        status = 0
        res = Sentence()
        for a in expr:
            if status == 0:
                if (a != "w"):
                    coef += a
                else:
                    status = 1
            if status == 1:
                if (a in ["w", "("]):
                    continue
                elif (a == "<"):
                    if word:
                        words *= Word([int(i.strip()) for i in word.split(",") if i.strip()])
                        word = ""
                elif (a == ">"):
                    words *= self.relations[Word([int(i.strip()) for i in word.split(",") if i.strip()])]
                    word = ""
                elif (a == ")"):
                    words *= Word([int(i.strip()) for i in word.split(",") if i.strip()])
                    coef = (sign[coef] if coef in sign else sp.parse_expr(coef if coef[-1] != "*" else coef[:-1]))
                    res += coef*words

                    status = 0
                    coef, word, words = "", "", Sentence({Word():1})
                else:
                    word += a
        return res

def auto_calculate(alg):
    while True:
        text = input("Formula needs to change: ")
        if (text and text != "exit"):
            print("Result: %s"%(alg.change(text)))
        else:
            break

'''
cartan_matrix = [[2, -1], [-1, 2]]

cartan_matrix = [[2, -1, 0], [-1, 2, -1], [0, -1, 2]]

cartan_matrix = [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]]
'''

if __name__ == "__main__":
    a = Word([1, 2, 1])
    b = Word([1, 1, 2])
    s1 = Sentence({a:1})
    s2 = Sentence({b:1})
    s = 2*s1 + s2
    A = qAlg(CartanMatrix = [[2, -1], [-1, 2]])
    A.change("(q+1)*w(1, <1, 1, 2>, 2)")

