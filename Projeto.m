1

# =====================================================
# ALGORITMO 7.1 - JACOBI
# =====================================================
function [x, k, ok] = jacobi(A, b, XO, TOL, N)
  n = length(b);
  XO = XO(:);  b = b(:);
  ok = false;
  k = 1;                                   # Passo 1
  while k <= N                             # Passo 2
    x = zeros(n, 1);
    for i = 1:n                            # Passo 3
      soma = 0;
      for j = 1:n
        if j != i
          soma = soma + A(i,j) * XO(j);    # usa só valores antigos
        end
      end
      x(i) = (-soma + b(i)) / A(i,i);
    end
    if norm(x - XO, inf) < TOL             # Passo 4
      ok = true;
      return;
    end
    k = k + 1;                             # Passo 5
    XO = x;                                # Passo 6
  end
  # Passo 7: ok permanece false (máx. de iterações excedido)
end

# =====================================================
# ALGORITMO 7.2 - GAUSS-SEIDEL
# =====================================================
function [x, k, ok] = gauss_seidel(A, b, XO, TOL, N)
  n = length(b);
  XO = XO(:);  b = b(:);
  ok = false;
  k = 1;                                   # Passo 1
  while k <= N                             # Passo 2
    x = zeros(n, 1);
    for i = 1:n                            # Passo 3
      s1 = 0;  s2 = 0;
      for j = 1:i-1
        s1 = s1 + A(i,j) * x(j);           # valores NOVOS (já calculados)
      end
      for j = i+1:n
        s2 = s2 + A(i,j) * XO(j);          # valores ANTIGOS
      end
      x(i) = (-s1 - s2 + b(i)) / A(i,i);
    end
    if norm(x - XO, inf) < TOL             # Passo 4
      ok = true;
      return;
    end
    k = k + 1;                             # Passo 5
    XO = x;                                # Passo 6
  end
end

# =====================================================
# ALGORITMO 7.3 - SRS 
# =====================================================
function [x, k, ok] = srs(A, b, XO, w, TOL, N)
  n = length(b);
  XO = XO(:);  b = b(:);
  ok = false;
  k = 1;                                   # Passo 1
  while k <= N                             # Passo 2
    x = zeros(n, 1);
    for i = 1:n                            # Passo 3
      s1 = 0;  s2 = 0;
      for j = 1:i-1
        s1 = s1 + A(i,j) * x(j);
      end
      for j = i+1:n
        s2 = s2 + A(i,j) * XO(j);
      end
      x(i) = (1 - w) * XO(i) + (w / A(i,i)) * (-s1 - s2 + b(i));
    end
    if norm(x - XO, inf) < TOL             # Passo 4
      ok = true;
      return;
    end
    k = k + 1;                             # Passo 5
    XO = x;                                # Passo 6
  end
end

# =====================================================
# PROGRAMA PRINCIPAL
# =====================================================
format long
clc

% ---------- Exemplo 1 da seção 7.3 (Burden) ----------
A = [ 10 -1  2  0;
      -1 11 -1  3;
       2 -1 10 -1;
       0  3 -1  8];
b = [6; 25; -11; 15];
XO = zeros(4, 1);
exata = [1; 2; -1; 1];
TOL = 1e-3;
N = 100;

disp("=== Exemplo 1: comparação dos três métodos (TOL = 1e-3) ===");

[xj, kj, okj] = jacobi(A, b, XO, TOL, N);
[xg, kg, okg] = gauss_seidel(A, b, XO, TOL, N);
[xs, ks, oks] = srs(A, b, XO, 1.1, TOL, N);

printf("\nJacobi        : %3d iterações | erro = %.3e | convergiu: %d\n", kj, norm(xj-exata, inf), okj);
disp(xj');
printf("\nGauss-Seidel  : %3d iterações | erro = %.3e | convergiu: %d\n", kg, norm(xg-exata, inf), okg);
disp(xg');
printf("\nSRS (w = 1.1) : %3d iterações | erro = %.3e | convergiu: %d\n", ks, norm(xs-exata, inf), oks);
disp(xs');

% ---------- Teste com vários valores de w ----------
disp("");
disp("=== SRS com diferentes valores de w (TOL = 1e-3) ===");
printf("%6s | %10s | %12s | %s\n", "w", "iterações", "erro", "convergiu");
printf("-------+------------+--------------+----------\n");
for w = [0.5 0.8 0.9 1.0 1.1 1.2 1.3 1.5 1.8 2.0]
  [x, k, ok] = srs(A, b, XO, w, TOL, N);
  printf("%6.2f | %10d | %12.3e | %d\n", w, k, norm(x-exata, inf), ok);
end
disp("(w = 1.0 equivale ao Gauss-Seidel)");

# ---------- Exercício 1 (duas primeiras iterações, w = 1.1, x0 = 0) ----------
disp("");
disp("=== Exercício 1: SRS com w = 1.1, duas primeiras iterações ===");
w = 1.1;

A1 = [3 -1 1; 3 6 2; 3 3 7];  b1 = [1; 0; 4];
disp("--- Item a ---");
x1 = srs(A1, b1, zeros(3,1), w, 1e-15, 1);
x2 = srs(A1, b1, zeros(3,1), w, 1e-15, 2);
printf("Iteração 1: "); disp(x1');
printf("Iteração 2: "); disp(x2');

A2 = [10 -1 0; -1 10 -2; 0 -2 10];  b2 = [9; 7; 6];
disp("--- Item b ---");
x1 = srs(A2, b2, zeros(3,1), w, 1e-15, 1);
x2 = srs(A2, b2, zeros(3,1), w, 1e-15, 2);
printf("Iteração 1: "); disp(x1');
printf("Iteração 2: "); disp(x2');