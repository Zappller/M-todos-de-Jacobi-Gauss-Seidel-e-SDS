import numpy as np
def pegaequacoeseincognitas():
    n = int(input("Informe o número equações: "))
    p = int(input("Informe o número informe o quantas incógnitas total: "))
    return tratamento(n,p)

def montamatriz(n,p,A):

    b = np.zeros((n,1))
    for i in range (n):
        print(f"\nEquação {i + 1}:")
        for j in range(p):                  # percorre cada incógnita
            A[i, j] = float(input(f"  Coeficiente de x{j + 1}: "))
        b[i, 0] = float(input("  Termo independente: "))
    return A, b
        
def jacobi(A, b, XO, TOL, N):
    n = len(b)
    b = b.flatten()              # b vira vetor 1D (n,)
    XO = np.array(XO, dtype=float)

    k = 1                                        # Passo 1
    while k <= N:                                # Passo 2
        x = np.zeros(n)
        for i in range(n):                       # Passo 3
            soma = 0.0
            for j in range(n):
                if j != i:
                    soma += A[i, j] * XO[j]
            x[i] = (-soma + b[i]) / A[i, i]

        if np.linalg.norm(x - XO) < TOL:         # Passo 4
            return x                             # sucesso

        k += 1                                   # Passo 5
        XO = x.copy()                            # Passo 6

    print("Número máximo de iterações excedido")  # Passo 7
    return None       

def tratamento(n,p):
    if (n <= 0):
        print("Para continuar é preciso que exista pelo menos uma equação")
        return pegaequacoeseincognitas()
    elif (p <= 0):
        print("Para continuar é preciso que exista pelo menos uma Incógnita")
        return pegaequacoeseincognitas()
    else:
        A = np.zeros((n, p))
        return montamatriz (n,p,A)


A, b = pegaequacoeseincognitas()

n = len(b)
XO = [float(input(f"Chute inicial de x{i + 1}: ")) for i in range(n)]
TOL = float(input("Tolerância: "))
N = int(input("Número máximo de iterações: "))

x = jacobi(A, b, XO, TOL, N)

if x is not None:
    print("\nSolução aproximada:")
    print(x)
















