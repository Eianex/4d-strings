# core-review7: derivación propia, escrita ANTES de leer las pruebas

Vistos antes de derivar (no es un examen a ciegas): los enunciados; los títulos de R14040-48 y R14080-88 en el registro
(incluida la fórmula k2 = 12a/(2a − b)); la carta /tmp/o5/PRIORITY.md; y cuatro líneas sueltas de core-allways.md
(definición de N y |N*/N|, «3 × cuadrado», una línea del argumento de masas y la conjetura «contando clases del álgebra derecha»).
No vistos: las pruebas de core-allways, core-otherthree y core-review6.

## 1. Tercio solo a la derecha

Γ red par autodual (22,6). N0 = vectores solo izquierdos, K = solo derechos. G finito, izquierda sin rotar, desplazamientos cualesquiera.
1. Primero se divide por todo H que no toca la derecha (ni sus fermiones): sale otra red Γ'. Queda G', donde todo elemento ≠ 1 toca la derecha.
2. Un operador solo izquierdo lleva la identidad a la derecha; en un sector de G' ≠ 1 no la hay. Así N = {n en N0' : fase(g,n) = 1}.
   N0'/N es dual de un grupo finito I de fases, y |N*/N| = |N0'*/N0'| |I|² = |K'*/K'| |I|². Vale con (−1)^F y con G' no abeliano.
3. θ de orden 3 sin vector derecho fijo. (1 − θ)Γ' es solo derecho y de rango 6, luego K' tiene rango 6. K' es un módulo libre sobre Z[ω], rango 3.
   Para rango 1 la matriz es c (2,−1;−1,2), determinante 3c². Para rango r: det = 3^r (det h)². Con r = 3: |K'*/K'| = 3 × cuadrado.
   No se usa que θ actúe trivialmente sobre K*/K. (Si es trivial, K es E6 o A2³: 3 o 27.)
4. Solo doses a la DERECHA (los desplazamientos izquierdos pueden llevar treses: están en H). e = media sobre P' es 0 en K' y 1 en K'*/K';
   e existe sobre los enteros 3-ádicos; luego 3 no divide |K'*/K'|. |I| divide |G'|, potencia de 2. Total: potencia de 2.
5. Regla de paridad, P' cíclico sin vector fijo: la parte 3 de K'*/K' vive en W = lo que deja quieto la parte de orden primo con 3.
   Cada bloque de ángulo de orden 3^j aporta disc Q(ζ) = 3^(3^(j−1)(2j−1)), exponente impar, por un cuadrado.
   Paridad del exponente de 3 = número de planos cuyo ángulo tiene orden potencia de 3 exacta (1/3, 1/9...).
   - (1,1,1)/3: 3 planos, impar. (1,1,2)/6: 1, impar. (1,4,5)/12: 1, impar.
   - Tercio que deja un plano quieto y nada más: A2+A2, exponente 2, par (parte girada; el plano quieto depende de su tamaño).
   - (1,2,3)/6: su tercio (1,2,0)/3 deja un plano quieto, y AUN ASÍ impar (A5+A1, D4+A2, E6).
   - (1,1,3)/6 sobre D6 (−1 por dos ciclos de tres): su tercio deja un plano quieto y K = D6 da 4: ningún tres de K.
   - Si un tercio gira los tres planos, da igual unirlo a orden 4 u 8: el paso 3 solo usa θ.
   - Ocho y un tercio que conmutan: θ solo puede tocar un plano; det(1 − g) deja |K*/K| en 1, 2, 3 o 6; solo E6 (3) existe y no tiene orden 24. No hay caso.
6. Masas. La parte 3 de K*/K es suma ortogonal de cíclicos; exponente total impar => hay un Z(3^(2k+1)); x = 3^k generador da x²/2 = u/3 exacto, 3 no divide u.
   Se toma (λ_L, λ_R) en Γ con esa clase y λ_R sin estabilizador: la suma sobre G no se anula. Entonces α'M²/4 = u/3 + entero. Siempre tercios exactos.
7. No hay recíproco: la cuerda sin giro en el punto E8 × E8 × E6 ya tiene 3 clases.

## 2. Izquierda también girada

1. K = vectores solo derechos. Si tiene rango 6, el paso 1.3 sigue: |K*/K| = 3 × cuadrado, aunque θ mueva las clases.
2. Peso total μ = Σ d² de las clases (d = dimensión cuántica). μ(V_N0) = |K*/K|. Dividir por un grupo fiel multiplica por su orden al cuadrado;
   ampliar por operadores solo izquierdos de sectores h (h no toca la derecha => no mueve las clases => d = 1) divide por un entero al cuadrado.
   μ_final = |K*/K| × (racional)², luego 3 × cuadrado. Izquierda y derecha tienen el mismo μ.
3. El NÚMERO de clases no: un signo que cambia x en −x junta clases. Con A = clases antes y σ: número = (|A| + |A^σ|)/2 + 3|A^σ|.
   Z3: 5 clases, 1+1+4+3+3 = 12 = 3 × 2².
4. Cuerda a mano: Γ = A2³ + E8 + E8 (izq.) pegada a A2³ (der.). Giro derecho (1,1,−2)/6: tercio en los tres A2 y −1 en dos.
   Izquierda: −1 en los mismos dos A2; en un E8 raíz/2, en el otro w/3 con w² = 6.
   Mitad: izq. 4/16 + 1/4 = 1/2, der. 1/2: cierra. Tercio: izq. 6/18 = 1/3, der. 0 (contando desde 1/2): múltiplo de 1/3, cierra.
   A = 27 × 9 = 243, A^σ = 27: número 135 + 81 = 216 = 3 × 72, y 72 no es cuadrado. Peso 243 × 4 = 972 = 3 × 18².
5. Tercios de masa: el paso 1.6 usa solo λ_R y la suma sobre G. Sobrevive tal cual.
6. Hipótesis de rango 6: ningún bloque racional común a las dos rotaciones. Con órdenes 2, 3, 4, 6 equivale a «sin tamaño neutro»;
   con 5, 8, 12 no (izquierda 1/12, derecha 5/12). Con el mismo tercio a los dos lados y tamaño genérico K = 0: no hay cuenta (contraejemplo).

## 3. D = 8 sin suponer color equilibrado

a = netos (3,2), b = netos (3bar,1), T = 2a − b. C_k, W_k trazas en 3 y 2; tr C⁵ = (5/6) C2 C3.
I10 = (C3/6) [ T (C2 − p1)/24 + a W2/2 ]. La única dos-forma paga X4 = p1 − k3 C2 − k2 W2.
1. T = 0: queda a C3 W2/12, nadie paga: a = 0.
2. T ≠ 0: k3 = 1 y k2 T = 12 a. Por positividad de k2, T > 0 si a > 0, o sea b < 2a.
3. Luego basta b ≥ 2a: «no hay más quarks zurdos que antiquarks zurdos». El equilibrio exacto (b = 2a) sobra a medias.
4. Si 0 ≤ b < 2a: k2/k3 = 12a/(2a − b) ≥ 6, y a nivel árbol α3/α2 = k2/k3. b = 0 da 6; a = b = 1 da 12.
   Si k2 = k3: b = −10a, diez tripletes sin fuerza débil y de la mano del quark por doblete.
5. No se puede quitar del todo por estas sumas: (a,b) = (1,1), k3 = 1, k2 = 12 las cumple, gravedad incluida. No conozco cuerda con eso.
6. Por qué D = 4 no la necesita: insertar C³ da peso modular 3 − (D − 2)/2. D = 4: peso 2, término constante 0. D = 8: peso 0, constante libre.
