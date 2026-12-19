# R111 y R112 · Desplazamientos en la copia 0: más puntos de tres familias y el «mod 3» cae

Registros R111 y R112. Continúan la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código en `tests/test_copy0_shift_scan.py` y en
`tests/test_three_family_hypercharge.py::test_copy0_three_family_point`. Se
usan las funciones nuevas de `src/strings4d/hidden_shift_scan.py`. Los datos de
red son exactos. Las trazas con giro se calculan en coma flotante y se redondean
a semienteros (tolerancia 1e-6).

> **Corrección (R114, 15 de diciembre, más tarde).** La búsqueda de hipercarga de
> R110 tenía mal el signo de los pares vectoriales de quarks (Y_i = Y_j en lugar de
> Y_i + Y_j = 0). Repetida con la corrección: **en P0 sigue sin haber hipercarga**
> para ninguna elección de ocultos rotos. Cambia la causa: con SU(3)′ sin romper el
> sector de dobletes de quarks deja dos subespacios y falla el sector (3̄,1). El barrido
> completo de los 16172 puntos está en [R114](hidden-neutral-scan.md).

## La pregunta

[R099](three-family-scan.md) exploró desplazamientos ocultos en las copias 2 y
3, con la copia 0 sin desplazar y sin clases de pegado. Encontró 3 familias en
12 de 389 puntos y una regularidad sin demostrar: los dobletes netos de los dos
SU(2), s y t, cumplían siempre s ≡ t (mod 3). Faltaban:

* los desplazamientos en la **copia 0**, la copia que lleva el plano F;
* las **clases de pegado** (c, 0, c, c).

## La copia 0 y el plano F

El desplazamiento en la copia 0 tiene que ser **ortogonal a F**. Si no lo es,
no conmuta con la rotación derecha θ. Las raíces de E₆ ortogonales a F forman un
D₄, es decir un SO(8). El desplazamiento vive en su Cartan y se describe con
etiquetas de Kac de D₄: (s₁, s₂, s₃, s₄) con s₁ + 2s₂ + s₃ + s₄ ≤ 6 (el nodo
central tiene marca 2). Eso da y₀ = Σ sᵢ ωᵢ / 6, con ωᵢ los pesos fundamentales
de D₄. Hay **130** puntos así.

**Las clases de pegado están vacías (exacto).** El retículo de pesos de D₄
tiene cuatro clases. Los pesos fundamentales de los tres nodos exteriores
tienen etiquetas de Dynkin de E₆ semienteras: no son pesos de E₆. El del nodo
central está en la red de raíces de E₆. Por tanto, **los pesos de E₆
ortogonales a F son exactamente la red de raíces de D₄**, que es de clase cero.
Una palabra de pegado (c, 0, c, c) con c ≠ 0 necesita clase c en la copia 0. No
hay ningún desplazamiento ortogonal a F con esa forma. El recuento lo confirma:
de los **16172** puntos coherentes (y₀, y₂, y₃) (389 con y₀ = 0, los de R099),
ninguno tiene clase distinta de cero en las copias 2 o 3. «Coherente» quiere
decir aquí que 6y está en Γ^g y que se cumple el emparejamiento de niveles.

## R112 · Tres familias con un solo desplazamiento en la copia 0 (numérico)

Desplazamiento solo en la copia 0, con las copias 2 y 3 intactas. Hay 7 puntos.
Cuatro dan **3 dobletes netos de quarks para cada SU(2)**:

* (0,0,2,2), con 6y₀ = (0, −2, −1, −4, −3, 0) en coordenadas de raíz y norma
  y₀² = 1/3;
* (2,0,0,2), (2,0,2,0) y (2,0,2,2), sus imágenes por la simetría del diagrama
  de D₄ extendido.

Los otros tres, con un 6 en un nodo exterior, dan 0.

El punto **P0 = (0,0,2,2)**:

* **grupo gauge:** visible SU(3) × SU(2)_s × SU(2)_t × U(1)²; oculto SU(3)′ ×
  U(1)² (copia 0) × **E₆ × E₆** (copias 2 y 3, intactas);
* **anomalías:** nulas con las 22 cargas salvo un U(1) de Green–Schwarz;
* **sector oculto:** cada E₆ oculto lleva **3 veintisietes netos**, una especie
  de tres familias ocultas;
* **contenido visible:**
  * (2,3̄,1): 1 multiplete, que es además un 3̄′ de SU(3)′ (3 estados);
  * (2,3,1): 2;
  * (2,3̄,2): 1;
  * colorados con carga de SU(3)′: (1,3̄,2,3̄′) y (1,3,1,3′) × 4, entre otros.

  Netos: 3 dobletes de quarks para SU(2)_s y 3 para SU(2)_t.

**Hipercarga en P0 (numérico, búsqueda completa).** Con el algoritmo de
[R110](three-family-hypercharge.md), en las dos lecturas izquierda-derecha,
**no hay hipercarga** con el criterio estricto. Da igual qué grupos ocultos se
dejen sin romper: ninguno, SU(3)′, uno o los dos E₆, o cualquier combinación.
En todos los casos falla ya el sector de dobletes de quarks. La razón es que
algunos dobletes de quarks llevan carga de SU(3)′ y su hipercarga queda
atada a la de los demás.

## R111 · La regla «s ≡ t mod 3» es falsa en general (numérico)

Con desplazamiento en la copia 0 aparecen puntos con s − t = ±1 o ±2. Ejemplo
comprobado en el test: etiquetas D₄ (2,0,0,4) en la copia 0, E₆ (3,0,0,0,0,0)
en la copia 2 y (0,0,0,0,2,2) en la copia 3. Da (s, t) = (3, 1) familias, con
el signo de R088 −3 y −1. Es coherente: anomalías nulas salvo Green–Schwarz en
las 22 cargas, con un U(1) anómalo.

La regla de R099 vale en sus 389 puntos, con y₀ = 0. Ahí sigue siendo una
**observación numérica sin demostrar**. Lo que sí se demuestra con las
anomalías es esto: la identidad de Green–Schwarz T(x) = L(x)|x|²/4 obliga a que,
para todo U(1) X ortogonal a las dos raíces de SU(2),

  Σ_{dobletes solo de SU(2)_s} n·X = Σ_{dobletes solo de SU(2)_t} n·X

(los bidobletes se cancelan). Es una ligadura lineal entre los dos sectores. No
da por sí sola una congruencia módulo 3, y los contraejemplos muestran que no
existe ninguna sin condiciones extra.

**También cae «el 5 nunca sale».** En la muestra aparecen (s, t) = (−5, −1) y
(−2, −7).

## La muestra (numérico)

* los 7 puntos con solo la copia 0;
* 150 puntos al azar (semilla 20261215) entre los 15776 con la copia 0 y al
  menos otra copia desplazadas.

Recuento de (s, t), con el signo de R088:

| (s, t) | puntos |
|---|---|
| (-1, -1) | 51 |
| (-2, -2) | 16 |
| (-2, -1) | 16 |
| (-1, -2) | 14 |
| (0, 0) | 10 |
| (1, 1) | 8 |
| (-3, -1) | 6 |
| (-3, -3) | 3 |
| (-1, -3) | 3 |
| (0, -1) | 3 |
| (-4, -1) | 2 |
| (-1, -4) | 2 |
| (0, -3) | 2 |
| (0, -2) | 2 |
| (1, 0) | 2 |
| (-6, 0) | 1 |
| (-5, -1) | 1 |
| (-4, -4) | 1 |
| (-3, -2) | 1 |
| (-3, 0) | 1 |
| (-2, -7) | 1 |
| (-2, 0) | 1 |
| (-1, 0) | 1 |
| (0, -6) | 1 |
| (2, 2) | 1 |

Total: 150 puntos. **(−3, −3) en 3 puntos** (3/150). En 51 puntos s − t no es múltiplo de 3.

## Lectura

* Los puntos de tres familias **no son raros**: un solo desplazamiento de la
  copia 0 basta, y la muestra al azar encuentra más.
* La aritmética «mod 3» de R099 era un efecto de la parte explorada, no una ley.
* La hipercarga sigue siendo el obstáculo en los dos puntos estudiados a fondo
  (R099 y P0): los exóticos de color con carga oculta fijan Y mal.

## Límites

* La muestra es el 1 % de los 15776 puntos. No es un barrido completo.
* Solo índice quiral; no se calcula el espectro vectorial.
* Solo desplazamientos de orden que divide a 6 (primos 2 y 3).
