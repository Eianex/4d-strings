# R094 · Una compleción que no es 6A sobre otra red: A₁₁D₇E₆

Registro R094. Continúa la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código en `tests/test_a11d7e6_completion.py`,
con el módulo nuevo `src/strings4d/niemeier_completion.py`. Los datos de red
son exactos; las trazas con giro se calculan en coma flotante, con tolerancia
1e-7, y se redondean a enteros.

## La pregunta

[R090](non-6a-completions.md) vio que, en N(E₆⁴), los estados de norma dos del
diagnóstico de R067 son materia real en los sectores donde g^k no mueve la
izquierda. ¿Depende eso de la red de Niemeier? Una red de Niemeier es una red
par y unimodular de dimensión 24. A₁₁D₇E₆ es la que se obtiene pegando las
redes de raíces A₁₁, D₇ y E₆ con la palabra (1, 1, 1). Es la candidata natural,
porque tiene un sumando E₆ que puede ser la E₆ visible sin tocarla.

## La construcción

* **E₆ visible:** la componente E₆, con g = 1 en ella. El desplazamiento visible
  es el mismo que antes (000240 o 000123).
* **Plano F = A₂(2)** dentro de D₇. En coordenadas ortonormales de R⁷:
  * para el giro de orden 3, u = (1,1,1,0,0,0,1) y w = (0,0,0,0,0,0,−2);
  * para el de orden 2, u = (0,0,1,1,1,1,0) y w = (0,0,−2,0,0,0,0).

  En los dos casos u² = w² = 4 y u·w = −2. Además el plano es primitivo y g lo
  deja fijo.
* **Giro izquierdo:** elementos de Weyl. En A₁₁ son permutaciones de las 12
  coordenadas; en D₇, permutaciones con un número par de cambios de signo:
  * **orden 3:** ciclos 3⁴ en A₁₁ y (123)(456) en D₇. La forma de marco es
    1⁶3⁶, como IV²;
  * **orden 2:** ciclos 2⁶ en A₁₁ y dos cambios de signo en D₇. La forma de
    marco es 1⁸2⁸, como IV³.
* **A la derecha,** la misma rotación Z₆-II θ.

**Coherencia (numérico, exacto).** En los dos casos:

* Γ es par y unimodular de signatura (22, 6);
* g³ es par y el espín está cuantizado;
* el levantamiento estándar no necesita signos en las órbitas;
* las degeneraciones D_k² = det′(1 − g^k)/|disc| son cuadrados perfectos:
  8748/972, 6561/729 y 16/4 = 9, 9 y 4 (orden 3); 3072/192, 9/9 y 4096/64 =
  16, 1 y 64 (orden 2).

## Lo que sale

**El patrón de R090 se repite exactamente (numérico).** Con el desplazamiento
000123:

| Giro | Sector trivial a la izquierda | Parte de norma dos frente al diagnóstico de R067 |
|---|---|---|
| orden 3 | k = 3 (1/2) | **½** en sus 24 etiquetas, como IV² |
| orden 2 | k = 2 (1/3) | igual en 54 de 162 etiquetas y cero en 108, como IV³ |

Además se cumple la factorización de [R093](hidden-power-gauge.md) con las
mismas tablas R_s. En los demás sectores las normas visibles quedan por debajo
de 2, y el sector sin giro coincide con el diagnóstico de k = 0. **Conclusión:**
los factores ½ y 54/162 no dependen de la red de Niemeier ni del giro oculto.
Solo dependen de θ y del desplazamiento visible.

**Anomalías:** solo queda la forma universal de Green–Schwarz, con un U(1)
anómalo. La anomalía cúbica de SU(3) se anula.

**Familias de 000123.** Contamos los dobletes de quarks netos para cada uno de
los dos SU(2) visibles, con el signo de R088 (−1 por familia):

* orden 3: 0 y 0;
* orden 2: **8 para SU(2)_s y 2 para SU(2)_t**.

El número de familias depende de la red y del giro oculto. Con el mismo tipo de
giro, N(E₆⁴) daba 0 (IV²) y 2 y 2 (IV³). Siguiendo la dirección del
propietario, es una pregunta abierta, no un defecto.

**Grupo oculto.** Lo da el recuento de dimensiones (Cartan fijo más órbitas de
raíces); la identificación es **heurística**, por centralizadores estándar:

* orden 3: A₁₁ da 3 + 44 = 47 = SU(4)³ × U(1)²; D₇ ∩ F^⊥ = A₂ + A₃ da 1 + 6 = 7
  = U(1)² × SU(2) × U(1)²;
* orden 2: A₁₁ da 5 + 66 = 71 = SU(6)² × U(1); D₇ ∩ F^⊥ = A₂ + A₃ da 3 + 12 =
  15 = SU(3) × SU(2)² × U(1).

## Límites

* Solo probamos A₁₁D₇E₆, con un plano F y una elección de giro por orden. No
  construimos E₈³.
* Probamos el desplazamiento 000123. 000240 se puede probar con el mismo código.
* La identificación de los grupos ocultos no se ha comprobado con trazas en la
  imagen de desplazamiento, como sí se hizo en R092 para N(E₆⁴).
