# Revisión adversarial del origen: ¿los quarks observados caben solo en D = 4?

## A0. Derivación hecha antes de leer las demostraciones (solo con los enunciados)

Notación. D dimensiones planas, gauge en corrientes zurdas, x un vector de fugacidades,
K(x) su forma de niveles (K = |x|² en la red). Suma quiral sobre TODO el sector de Ramond derecho:

    Φ(τ,x) = Σ_estados (quiralidad) exp(Q·x) q^(L0-1)  = a/q + S(x) + O(q),   S(x) = Σ_n S_n(x)

(S_n lleva ya el 1/n!). a = número neto de gravitinos (vacío zurdo). Φ es invariante modular de peso
1 - D/2 (los D-2 osciladores transversos) salvo el factor de índice K. Entonces
exp(-K E2/24) Φ tiene coeficientes de Taylor M_n modulares de peso 1 - D/2 + n, y Δ·M_n es
holomorfa de peso w = 13 - D/2 + n; es cuspidal si a = 0.

Consecuencias (a = 0):
* w = 14, es decir n = D/2 + 1: M_n = 0, o sea S_n = (K/24) S_(n-2) - (K/24)²/2 S_(n-4) + ...
  Es exactamente la anomalía pura con el mecanismo de Green-Schwarz de un solo B.
* w < 12, n < D/2 - 1: M_n = 0. w = 12, n = D/2 - 1: libre. w >= 16, n >= D/2 + 3: libre.
* Regla: una pauta de materia cuyo primer grado no nulo es d existe solo si
  **d = D/2 - 1 o d >= D/2 + 3**. Paridad: n = D/2 + 1 mod 2 (CPT), así que d impar en D = 4, 8 y par en D = 2, 6, 10.
* 16 de SO(10): d = 5 (invariante de Pfaff). D = 4: 5 >= 5, sí. D = 8: 5 = D/2 + 1, no.
  En D = 2, 6, 10 el 16 y su conjugado son el mismo campo con la misma quiralidad: "número neto de 16" no está definido.
* Familia sin grupo unificado: S = (color+leptón)(2cosh w - 2cosh z), z = T3 derecho. Parte impar: S1 = S3 = 0,
  S5 = (tr c³ + 3b tr c² - 24 b³)(w² - z²)/6. Mismo d = 5, misma conclusión en D = 8.

Hipótesis que necesito:
1. heterótica perturbativa, D plano, gauge en corrientes zurdas (los U(1) derechos quedan fuera), niveles positivos;
2. supersimetría de hoja derecha: basta el índice de Ramond. NO hace falta supersimetría en el espacio ni ausencia
   de taquiones (el taquión está en NS; en R L0 - c/24 >= 0), así que no hay polos nuevos;
3. sectores torcidos: la suma sobre todos ellos recupera SL(2,Z) entero; no hay nivel N ni caracteres en la suma TOTAL;
4. sin exóticos netos. SO(10) nivel <= 2: solo el 16 es complejo y sin masa. A nivel >= 3 entra el 144, con índice quíntico 11
   veces el del 16, y S5 = 0 ya no implica cero 16;
5. color tipo vector y solo dobletes y singletes débiles netos. Con tripletes débiles, 4 (3,2) + (3*,3) + 5 (3*,1) cumple
   S3 = S5 = 0 en color³ y color³·débil²;
6. con teoría de campos sola NO sale: en D = 8 la anomalía tr c³ tr w² está factorizada y la cancelaría otro campo B con
   dH = tr w² sin color. Es la cuerda (un B, niveles positivos para todos) la que lo impide;
7. **la definición de familia.** "Quark y antiquark distintos a igual quiralidad" solo tiene sentido en D = 4k: usarla
   descarta D = 2, 6, 10 por definición, no por dinámica.

**Punto de ataque.** La otra forma, válida en cualquier D, de decir lo observado: las componentes de una quiralidad del quark
son dobletes débiles, las de la otra singletes (así el Higgs les da masa), y el color no distingue. En D = 4k equivale
a lo anterior. En D = 4k + 2 la pauta es S = (color+leptón)(2cosh w - 2cosh z), parte PAR, d = 2:
* D = 10: 2 no es 4 ni >= 8: prohibido. D = 2: S2 = (K/24) S0, igual para todos los grupos: color sin red y débil con red es
  imposible. D = 6: d = 2 = D/2 - 1: **permitido**.
* En D = 6 la única condición es S4 = (K/24) S2. Con n dobletes de quarks netos y T dobletes netos en total, niveles
  (k3, k2): T k3 = 12 n y k2 = 1. Con familias exactas (T = 4n): (k3, k2, kY) = (3, 1, 3). A nivel 1: 8n dobletes leptónicos más.
Por tanto espero que el enunciado resista en D = 8 y necesite una hipótesis en D = 6. Hay que construir el ejemplo.
