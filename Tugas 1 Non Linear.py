import math

# ==============================================================
# FUNGSI UTAMA
# ==============================================================

# g1B: x = (10 - x²) / y
def g1B(x, y):
    if y == 0:
        return None
    return (10 - x**2) / y

# g2A: y = sqrt((57 - y) / (3x))
def g2A(x, y):
    if x == 0:
        return None
    val = (57 - y) / (3 * x)
    if val < 0:
        return None
    return math.sqrt(val)

# Fungsi sistem asli
def f1(x, y):
    return x**2 + x*y - 10

def f2(x, y):
    return y + 3*x*y**2 - 57

# Turunan parsial (untuk Newton–Raphson)
def df1_dx(x, y):
    return 2*x + y

def df1_dy(x, y):
    return x

def df2_dx(x, y):
    return 3*y**2

def df2_dy(x, y):
    return 1 + 6*x*y

# ==============================================================
# IDENTITAS
# ==============================================================

print("="*80)
print("SOLUSI SISTEM PERSAMAAN NON-LINEAR")
print("Mustofa Ahmad Rusli")
print("NIM: 21120123120034  (NIMx = 34 mod 4 = 2 → g1B & g2A)")
print("="*80)
print("f₁(x, y) = x² + xy - 10 = 0")
print("f₂(x, y) = y + 3xy² - 57 = 0")
print("Tebakan awal: x₀ = 1.5, y₀ = 3.5")
print("Toleransi (ε): 0.000001")
print("="*80)

epsilon = 1e-6
max_iter = 100

# ==============================================================
# 1️⃣ Iterasi Titik Tetap – JACOBI (g1B & g2A)
# ==============================================================

print("\n### SOLUSI 1: METODE ITERASI TITIK TETAP - JACOBI (g1B dan g2A) ###\n")
print("x_{r+1} = (10 - x_r²) / y_r   [g1B]")
print("y_{r+1} = sqrt((57 - y_r) / (3*x_r))   [g2A]")
print("-"*80)
print(f"{'r':<5}{'x':<12}{'y':<12}{'|Δx|':<12}{'|Δy|':<12}")
print("-"*80)

x, y = 1.5, 3.5
converged = False

for r in range(max_iter):
    x_old, y_old = x, y
    x_new = g1B(x_old, y_old)
    y_new = g2A(x_old, y_old)
    if x_new is None or y_new is None:
        print(f"Iterasi gagal pada r={r}")
        break
    dx, dy = abs(x_new - x_old), abs(y_new - y_old)
    print(f"{r:<5}{x_new:<12.6f}{y_new:<12.6f}{dx:<12.6f}{dy:<12.6f}")
    x, y = x_new, y_new
    if dx < epsilon and dy < epsilon:
        converged = True
        print(f"\nKONVERGEN pada iterasi ke-{r}")
        break

if not converged:
    print(f"\nTIDAK KONVERGEN setelah {max_iter} iterasi")
print(f"\nAkar hampiran: x = {x:.6f}, y = {y:.6f}")
print(f"Verifikasi: f₁={f1(x, y):.10f}, f₂={f2(x, y):.10f}")

# ==============================================================
# 2️⃣ Iterasi Titik Tetap – SEIDEL (g1B & g2A)
# ==============================================================

print("\n\n### SOLUSI 2: METODE ITERASI TITIK TETAP - SEIDEL (g1B dan g2A) ###\n")
print("x_{r+1} = (10 - x_r²) / y_r   [g1B]")
print("y_{r+1} = sqrt((57 - y_r) / (3*x_{r+1}))   [g2A dengan x baru]")
print("-"*80)
print(f"{'r':<5}{'x':<12}{'y':<12}{'|Δx|':<12}{'|Δy|':<12}")
print("-"*80)

x, y = 1.5, 3.5
converged = False

for r in range(max_iter):
    x_old, y_old = x, y
    x_new = g1B(x_old, y_old)
    if x_new is None:
        print(f"Iterasi gagal pada r={r}")
        break
    y_new = g2A(x_new, y_old)
    if y_new is None:
        print(f"Iterasi gagal pada r={r}")
        break
    dx, dy = abs(x_new - x_old), abs(y_new - y_old)
    print(f"{r:<5}{x_new:<12.6f}{y_new:<12.6f}{dx:<12.6f}{dy:<12.6f}")
    x, y = x_new, y_new
    if dx < epsilon and dy < epsilon:
        converged = True
        print(f"\nKONVERGEN pada iterasi ke-{r}")
        break

if not converged:
    print(f"\nTIDAK KONVERGEN setelah {max_iter} iterasi")
print(f"\nAkar hampiran: x = {x:.6f}, y = {y:.6f}")
print(f"Verifikasi: f₁={f1(x, y):.10f}, f₂={f2(x, y):.10f}")

# ==============================================================
# 3️⃣ Metode Newton–Raphson
# ==============================================================

print("\n\n### SOLUSI 3: METODE NEWTON–RAPHSON ###\n")
print("-"*80)
print(f"{'r':<5}{'x':<12}{'y':<12}{'|Δx|':<12}{'|Δy|':<12}")
print("-"*80)

x, y = 1.5, 3.5
converged = False

for r in range(max_iter):
    u, v = f1(x, y), f2(x, y)
    du_dx, du_dy = df1_dx(x, y), df1_dy(x, y)
    dv_dx, dv_dy = df2_dx(x, y), df2_dy(x, y)
    det = du_dx * dv_dy - du_dy * dv_dx
    if abs(det) < 1e-12:
        print(f"Determinan terlalu kecil pada r={r}")
        break
    x_new = x - (u * dv_dy - v * du_dy) / det
    y_new = y + (u * dv_dx - v * du_dx) / det
    dx, dy = abs(x_new - x), abs(y_new - y)
    print(f"{r:<5}{x_new:<12.6f}{y_new:<12.6f}{dx:<12.6f}{dy:<12.6f}")
    x, y = x_new, y_new
    if dx < epsilon and dy < epsilon:
        converged = True
        print(f"\nKONVERGEN pada iterasi ke-{r}")
        break

if not converged:
    print(f"\nTIDAK KONVERGEN setelah {max_iter} iterasi")
print(f"\nAkar hampiran: x = {x:.6f}, y = {y:.6f}")
print(f"Verifikasi: f₁={f1(x, y):.10f}, f₂={f2(x, y):.10f}")

# ==============================================================
# 4️⃣ Metode Secant
# ==============================================================

print("\n\n### SOLUSI 4: METODE SECANT ###\n")
print("-"*80)
print(f"{'r':<5}{'x':<12}{'y':<12}{'|Δx|':<12}{'|Δy|':<12}")
print("-"*80)

x, y = 1.5, 3.5
x_prev, y_prev = 1.4, 3.4
h = 0.0001
converged = False

for r in range(max_iter):
    u, v = f1(x, y), f2(x, y)
    du_dx = (f1(x + h, y) - f1(x, y)) / h
    du_dy = (f1(x, y + h) - f1(x, y)) / h
    dv_dx = (f2(x + h, y) - f2(x, y)) / h
    dv_dy = (f2(x, y + h) - f2(x, y)) / h
    det = du_dx * dv_dy - du_dy * dv_dx
    if abs(det) < 1e-12:
        print(f"Determinan terlalu kecil pada r={r}")
        break
    x_new = x - (u * dv_dy - v * du_dy) / det
    y_new = y + (u * dv_dx - v * du_dx) / det
    dx, dy = abs(x_new - x), abs(y_new - y)
    print(f"{r:<5}{x_new:<12.6f}{y_new:<12.6f}{dx:<12.6f}{dy:<12.6f}")
    x_prev, y_prev = x, y
    x, y = x_new, y_new
    if dx < epsilon and dy < epsilon:
        converged = True
        print(f"\nKONVERGEN pada iterasi ke-{r}")
        break

if not converged:
    print(f"\nTIDAK KONVERGEN setelah {max_iter} iterasi")
print(f"\nAkar hampiran: x = {x:.6f}, y = {y:.6f}")
print(f"Verifikasi: f₁={f1(x, y):.10f}, f₂={f2(x, y):.10f}")

# ==============================================================
# 5️⃣ Analisis Akhir
# ==============================================================

print("\n\n" + "="*80)
print("ANALISIS KONVERGENSI")
print("="*80)
print("1. Metode Iterasi Titik Tetap (Jacobi & Seidel): Konvergensi bergantung pada")
print("   bentuk fungsi iterasi dan syarat |∂g₁/∂x| + |∂g₁/∂y| < 1.")
print("   Seidel lebih cepat karena memakai nilai baru langsung.")
print("2. Newton–Raphson: Konvergen paling cepat (orde ≈2).")
print("3. Secant: Konvergen cukup cepat (orde ≈1.618, rasio emas).")
print("Akar sejati sistem: x ≈ 2.000000, y ≈ 3.000000")
print("="*80)
