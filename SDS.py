import numpy as np

def pegaequacoeseincognitas():
    n = int(input("Informe o número de equações: "))
    p = int(input("Informe o número total de incógnitas: "))
    return tratamento(n, p)

def montamatriz(n, p, A):
    b = np.zeros((n, 1))
    for i in range(n):
        print(f"\nEquação {i + 1}:")
        for j in range(p):
            A[i, j] = float(input(f"  Coeficiente de x{j + 1}: "))
        b[i, 0] = float(input("  Termo independente: "))
    return A, b

def tratamento(n, p):
    if n <= 0:
        print("Para continuar é preciso que exista pelo menos uma equação")
        return pegaequacoeseincognitas()
    elif p <= 0:
        print("Para continuar é preciso que exista pelo menos uma incógnita")
        return pegaequacoeseincognitas()
    elif n != p:
        print("O método exige sistema quadrado (n = p)")
        return pegaequacoeseincognitas()
    else:
        A = np.zeros((n, p))
        return montamatriz(n, p, A)

def srs(A, b, XO, w, TOL, N):
    n = len(b)
    b = b.flatten()
    XO = np.array(XO, dtype=float)

    k = 1                                           # Passo 1
    while k <= N:                                   # Passo 2
        x = np.zeros(n)
        for i in range(n):                          # Passo 3
            soma1 = 0.0
            for j in range(i):                      # j < i: valores NOVOS (x)
                soma1 += A[i, j] * x[j]

            soma2 = 0.0
            for j in range(i + 1, n):               # j > i: valores ANTIGOS (XO)
                soma2 += A[i, j] * XO[j]

            x[i] = (1 - w) * XO[i] + (w / A[i, i]) * (-soma1 - soma2 + b[i])

        if np.linalg.norm(x - XO) < TOL:            # Passo 4
            return x                                # sucesso

        k += 1                                      # Passo 5
        XO = x.copy()                               # Passo 6

    print("Número máximo de iterações excedido")    # Passo 7
    return None


A, b = pegaequacoeseincognitas()

n = len(b)
XO = [float(input(f"Chute inicial de x{i + 1}: ")) for i in range(n)]
w = float(input("Parâmetro ω (entre 0 e 2): "))
TOL = float(input("Tolerância: "))
N = int(input("Número máximo de iterações: "))

x = srs(A, b, XO, w, TOL, N)

if x is not None:
    print("\nSolução aproximada:")
    print(x)