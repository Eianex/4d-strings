# core-lightspin: derivación propia, escrita ANTES de leer la prueba de core-joining

Notación por lado: coste a (contenido 24a), regla de unión de peso b, largos α_r (suma 0), ρ = Σ α_r ln(z - z_r),
S = Σ α_r z_r, V = z12 z23 z31, z0 el punto de unión, P = p1 α2 - p2 α1, M = α1 α2 α3 × (lado izq) × (lado der).

1. Exacto: ρ''(z0) = S⁴/(Πα · V²) y z_r - z0 = α_r z_rs z_rt / S. Un lado sin regla de unión y con tres estados de
   peso a da (Πα)^(-a/2). Escala: 3(a_L + a_R) + b_L + b_R = 6.
2. ∂X en z0 vale P V ρ''/S². Con una regla U·∂X (b = 1 + a) y giros propios σ_r (Σσ = 1), U = exp(iκH), κ² = 2a:
   lado = P (Πα)^(-1/2) Π α_r^(-2a σ_r).
3. Relatividad (vértices cúbicos en el cono de luz): M = P^λ Π α_r^(-λ_r). El exponente tiene un VALOR exacto,
   no basta con que sea entero.
4. Límite blando α3 -> 0: M ~ α3^(h_L + h_R - 2) (P/α3)^n, h = peso de lo que queda al juntar el estado 3 con la
   regla de unión. Hace falta h_L + h_R = 2. Gravitón: queda ∂X en cada lado, h = 1. Entonces cada lado es
   (A) U = ∂X, a = 1, b = 0, o (B) b = 1 + a. Con la suma 6: (A,A) = 1 + 1; (A,B) = 1 + 1/2; (B,B) = a_L + a_R = 1.
   El gravitón solo ya quita 1/4 + 1/4.
5. Fotón con giro en la izquierda: h_L = 1 exige h_R = 1, una corriente. En (B,B) el lado derecho puede compensar:
   V con regla V·j (como el fotón de Kaluza-Klein) da α3^(1 - 2a_R), y el total es P/α3 para TODO a_L + a_R = 1.
   Sospecha: la emisión de luz por sí sola NO quita 1/4 + 3/4.
6. Siguiente orden blando: la gravedad ve el giro propio. Si la corriente de giro del lado tiene nivel k (U Ū ~ 1 + z J/k):
   σ_L/k_L + σ_R/k_R = σ_L + σ_R para toda partícula. Gravitón (1,1) y luz (1,0): k_L = k_R = 1. Un campo de giro 1
   a nivel 1 pesa al menos 1/2: a_L, a_R >= 1/2, y con suma 1 quedan 1/2 y 1/2. Vale para cualquier segundo campo.
7. Si toda partícula reparte su giro por igual (σ_L = σ_R) el punto 6 calla. Entonces la luz lleva 1/2 en cada lado, y
   una regla que quita 1, 0 o -1 no puede dejar intacta a la partícula que la emite: esa luz no tiene carga.
