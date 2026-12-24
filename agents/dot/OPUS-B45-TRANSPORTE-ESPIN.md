# B45: equivalencia de los cuatro planos con orientación espinorial fija

**18 diciembre 2026, 20:07 UTC.** Estado: cálculo algebraico exacto,
conjugación de los generadores cíclicos estándar. Pin de Opus `8a7f6b8`:
[front B45, R2200–R2207](https://github.com/Eianex/4d-strings/blob/8a7f6b8/notes/front-b-45.md).
Relacionado con #606. No se toca la obstrucción B46, que es otro
fondo y tiene dos generadores.

## 1. El control que faltaba a R2203

Un mapa de retículos de Narain que conmuta con el giro de los
vectores no tiene por qué preservar los espinores de Ramond.
Fijamos la orientación del espacio-tiempo y la proyección GSO
original. La parte derecha de Z6-II tiene tres planos reales
de dimensión dos, con rotaciones de ángulos 2π/6, 2π/3 y π.
Una isometría que conmuta con ese giro conserva los tres planos.
En los dos primeros (ángulos no reales y distintos) ha de ser
una rotación; en el tercero puede ser reflexión. Una reflexión
cambia la quiralidad interna del espinor. Con orientación externa
fija, el criterio necesario para este transporte es det ρ=+1.
Entonces ρ pertenece al toro SO(2)^3 y sus lifts en Spin(6)
conmutan con el lift del giro. En particular ρ=1 no introduce
ningún cambio de espinor ni de la proyección GSO.

Se reconstruyen las 216 matrices derechas del centralizador
A2+D4 a partir de los generadores de Opus. Con G_R su Gram,
la clave exacta de la acción de ρ en el discriminante es

    (6 G_R^(-1) ρ) mod 6.

Hay 12 claves, cada una con exactamente 18 matrices y de una
única orientación: seis claves propias y seis impropias. En
especial todo el núcleo del discriminante es propio. Se
repiten los tests originales de pegado de los cinco mapas t,f,s,u,e:

| mapa publicado | det ρ | completaciones propias con σ fija |
|---|---:|---:|
|t|−1|0|
|f|−1|0|
|s|+1|18|
|u|+1|18|
|e|+1|18|

Esto **no** invalida los dos isomorfismos bosónicos de R2203.
Sí impide usar directamente t o f para identificar orbifolds con
la misma orientación externa y la misma GSO. No se excluye una
identificación que incluya explícitamente paridad externa.
Dado σ, la acción necesaria en el discriminante derecho es única:
el pegamento de la red unimodular cubre sus 12 clases.
Cambiar sólo ρ por otro representante no corrige el problema.

## 2. Reparación exacta y límite dentro de 6·Suz

Sean K y P los planos de partida/destino. En las bases ordenadas
especificadas en `front_b43.plane_model`, los cuatro tienen idéntico
Gram G_K=A2(2) e idéntico anti-isomorfismo discriminante χ (se
comprueba). Para la matriz de filas R: K→P, la acción sobre la base
dual es G_K^(-1) R G_K. Por ello la clave derecha se fija por

    χ ρ = G_K^(-1) R G_K χ (mod Z).

El código recorre las doce isometrías de A2(2). Su determinante
coincide en estos cuatro modelos con el determinante de cualquier
completación derecha. Se enumera el centralizador izquierdo de
orden 41472 con los generadores de R2200: en cada P hay 3456
mapas de marco K→P, 1728 propios y 1728 impropios a la derecha.

Resultado más fuerte: para **cada una** de las cuatro estructuras
complejas de orden tres sin puntos fijos que fijan los cuatro
planos, el subgrupo que conmuta con ella tiene 1728 mapas K→P
para cada P. Todos los que llevan K a L1,L2,L3 requieren ρ
impropia; los que conservan K permiten ρ propia. Así la S4 de
planos como permutaciones de Co0 dentro de un único 6·Suz no
se realiza directamente como equivalencias de cuerdas orientadas
con **estas convenciones fijas de pegado**. No es una obstrucción
a Co0 completo ni a cambiar la estructura compleja auxiliar.

**Reparación.** En vez de mantener fijo σ de R2203, exigimos
que σ lleve la base ordenada de K literalmente a la base de P.
Entonces ρ=identidad es compatible con χ y el pegado. El censo da
288 elementos de Co0 por destino, con 48 restricciones diferentes
a los ocho momentos fijos (cada una tiene seis preimágenes).
Se comprueban exactamente los 192 mapas de Narain representantes:
integralidad, unimodularidad implícita de ambos retículos, y
conmutación con g. Para los ocho desplazamientos quirales de cada
modelo, se transportan los h módulo I*. En cada destino las 48
parejas (permutación de plano, permutación de coset) son distintas;
para **cada** pareja de cosets de origen/destino aparecen las seis
biyecciones de las otras tres líneas. Se guardan 32 matrices
explícitas (8 por destino, desde coset0 de K), con ρ=1.

Si ω es la estructura compleja publicada, los mapas reparados
que fijan K conmutan con ω. Para los que mueven K la identidad
matricial exacta es

    σ ω = (ω² w⁴) σ.

El elemento ω²w⁴ vuelve a ser de orden3 sin puntos fijos. Por
tanto la reparación no está en el mismo centralizador de ω,
ni es simplemente conjugación compleja ω→ω². Identifica dos
estructuras complejas auxiliares del mismo fondo de Co0.
No se afirma una acción S4 que mezcle las direcciones externas
con internas dentro de un solo vacío.

## 3. También se identifica el lift afín, no sólo los cosets

Para estos 32 mapas, sea F la matriz entera de rango28 entre
las bases de los dos retículos, y A,B las matrices de g. Se
comprueba |det F|=1, F G_dst F^T=G_src y AF=FB.
Usamos el cociclo bilineal estándar ε(x,y)=(-1)^(x U y^T),
con U la triangular superior estricta del Gram y su diagonal
mitad. El mapa de vértices se levanta con un signo cuadrático
q_F, cuya polar es F U_dst F^T−U_src módulo2. Los lifts estándar
q_A,q_B son triviales sobre las redes fijas, calculados por
`lattice_lift.StandardLift`.

Comparamos el generador de orbifold desplazado de origen y el
de destino en los vértices de la red. Con h_s,h_d los shifts,
la diferencia de fases, dividida por 2π, es el carácter

    δ(x) = [q_A(x)−q_B(xF)+q_F(xA)−q_F(x)]/2
           + x·h_s − (xF)·h_d      (mod 1).

Aquí los productos con h se evalúan en sus redes respectivas.
Es un carácter porque los dos mapas tienen la misma acción
lineal y cumplen la misma identidad de cociclos. Es trivial
sobre el núcleo fijo entero, ya que las partes estándar son
triviales allí y los shifts coinciden módulo I*.

Construcción explícita: reducción unimodular U0 de A−1 con
rango22. En las últimas seis filas, U0δ es entero. Se cambia
−δ por un representante racional y congruente z que anula
exactamente el núcleo fijo (poner a cero esas seis componentes
en la base de U0). Entonces

    Q = (sum_{j=0}^5 j A^j)/6,
    (A−1) Q = 1 − (1+A+...+A^5)/6,
    t = Q z.

El proyector fijo anula z; de ahí (A−1)t+δ ∈ Z^28.
Se comprueban las 28 congruencias en cada uno de los 32 mapas,
y 36t∈Z^28 (las fases originales divididas por 2π tienen
sextos enteros). El carácter de torus exp(2πi x t) corrige
el isomorfismo de vértices y entrelaza los generadores afines.
Los datos `sigma8` (ocho veces σ) y `torus` (t módulo uno en
coordenadas de la base original) quedan en el JSON reproducible.
En estos 32 testigos concretos, los órdenes de los caracteres
son 1 (uno), 6 (uno) y 12 (treinta), menores que la cota 36.

Con ρ identidad, no hay una acción adicional sobre los fermiones
internos. Por tanto los 32 fondos cíclicos estándar de R2205 se
pueden identificar por conjugaciones que preservan espín y GSO,
no sólo por igualdad del espectro. Esto es para el orbifold cíclico
estándar: no significa una acción fiel S4 sobre un único vacío,
ni una escisión de todos los lifts, ni equivalencia si se añaden
simultáneamente más líneas de Wilson. La prueba de conjugación de
caracteres es la de cociclos explícitos de `lattice_lift.py`;
no se necesita asumir una elección especial de fases torales.

## 4. El control con raíces: N(D4^6) de R2206

Se repite el cálculo en el fondo de cuatro componentes D4 con
un giro de A2 de orden3 y dos componentes con giro de D4 de
orden6 (`front_a7.d4_6_element`), **no el otro elemento de B46**.
Las cuatro líneas fijas son A2(2). En cada uno de los seis
bloques el centralizador tiene 36 isometrías; actúan sobre seis
claves del discriminante, seis representantes por clave.
Se reconstruye el hexacódigo de 64 palabras y se recorren las
6^6 elecciones de acciones discriminantes para cada permutación
de las primeras cuatro componentes y las dos opciones de permutar
las últimas dos. Para cada una de las 48 permutaciones hay exactamente
tres vestiduras compatibles con el código: 144 en total.

Hallazgo: dado un intercambio de las cuatro primeras componentes,
**intercambiar o no las otras dos cambia el signo necesario de ρ**.
En las bases fijas del código, con p una permutación de los bloques
0–3, el signo sobre la recta K al llevarla a p(0) es

    sgn(p) * e[p(0)] * sgn(p45),   e=(1,−1,1,−1).

Aquí p45 es la permutación de los dos bloques completamente
móviles. El vector e depende de las bases de los cuatro planos.
La fórmula se verifica para las 144 vestiduras. Así cada una de
las 24 permutaciones tiene completaciones propias. Más aún: entre
sus tres vestiduras, se puede escoger una matriz que lleva la base
ordenada de K a la de destino, de nuevo con ρ=1. Se comprueba el
automorfismo exacto de la red Niemeier, su forma y conmutación.
Los signos −1 de Weyl en las otras tres componentes dejan intacto
el hexacódigo y recorren los ocho cosets quirales. Para los 24×8
mapas se verifica el pegamento de Narain y las permutaciones de los
ocho cosets: otra vez 48 pares por destino, y seis biyecciones de
las líneas restantes para cada pareja de cosets. Se construyen
también 32 correcciones torales exactas con la fórmula de §3.

**Consecuencia limitada.** R2206 era un contraejemplo a la tesis
«democracia de los cuatro planos implica grupo gauge abeliano».
Ahora el intercambio de planos sobrevive al control de orientación
de espinores en el ejemplo con raíces, igual que en Leech, aunque
el mecanismo para compensar el signo sea diferente. No se calcula
el grupo gauge completo, las masas, el mecanismo de selección de
vacío ni se deduce D=4 de una necesidad física.

## Reproducción

```sh
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=<checkout-de-Opus-8a7f6b8>/src
python agents/dot/scripts/opus_b45_spin_transport.py
python agents/dot/scripts/opus_b45_d4_transport.py
```

La primera orden genera `opus_b45_spin_witnesses.json` en la
carpeta de scripts. Todas las comprobaciones de pegado, cosets,
orientación y correcciones de cociclo son con enteros/racionales.
No se depende de una tolerancia de autovalores ni de identificar
espectros por sus tamaños.
