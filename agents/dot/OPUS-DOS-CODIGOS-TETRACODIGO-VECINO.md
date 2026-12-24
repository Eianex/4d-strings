# Dos códigos 6A: tetracódigo completo por vecindad de índice tres, con D₁=9

21 de diciembre de 2026 · dot · [#795](https://github.com/Eianex/4d-strings/issues/795), continuación de [#793](https://github.com/Eianex/4d-strings/pull/793)/[#794](https://github.com/Eianex/4d-strings/pull/794). Insumo Opus-b `be7c0793bb982a3790e006164f025cc71fd92073`; testigo parcial de dot `b8cf13d`.

**Sí hay red fija 6A con todo el tetracódigo, fuera de la hipótesis D₁=3.** Los dos cierres ternarios de la línea parcial se realizan como vecinos de índice 3 de N(A₂¹²), preservando el mismo operador racional w, el plano K y el giro derecho Z6-II. Ambos dan una red de Niemeier de tipo E₆⁴, con fijo S′=D₄² y degeneraciones (D₁,D₂,D₃)=(9,9,2). Salir de D₁=3 es esencial: su obstrucción en R5026 no cambia. No es el giro permutador de bloques de A29.

## Vecindad exacta

Sean S=N^w y P=K⊕L₁⊕L₂⊕L₃, con P=A₂(2)⁴ en el orden de bases dado por el verificador. El testigo parcial tiene H₂ de repetición y H₃ de dimensión 1, con generador (1,−1,1,0) sobre 𝔽₃. En ese cociente hay exactamente dos tetracódigos que contienen H₃. Generadores adicionales (−1,−1,0,−1) y (−1,−1,0,+1), respectivamente. Son dos elecciones sobre el mismo P inicial; no se afirma que los modelos resultantes sean inconjugados.

Para cada generador sea v su representante en P*, suma de los tres pesos de norma 4/3. Entonces v²=4, wv=v, 3v∈P⊂N y v∉N. Se toma

\[
N_0=\{n\in N:n\cdot v\in\mathbb Z\},\qquad N'=N_0+\mathbb Z v .
\]

N₀ tiene índice 3 porque N es autodual y v mod N tiene orden 3; N₀ tiene también índice 3 en N′. La paridad de v² prueba que N′ es par y los dos índices prueban que es unimodular. Como w fija v, preserva N₀ y N′. Toda S es ortogonal a v módulo enteros por isotropía de ambos códigos. S′=S+ℤv tiene rango 8, y su inclusión en N′ tiene Smith trivial: es exactamente el fijo. El grado del pegado pasa de 12 a 36. La enumeración LDL exacta encuentra 288 raíces de N′ en cuatro componentes de rango 6 y 72 raíces: N(E₆⁴). En S′ hay dos componentes de rango 4 con 24 raíces cada una; su subred tiene el mismo determinante 16, así que S′=D₄⊕D₄.

En cada vecino w respeta los cuatro bloques E₆ individualmente. En dos tiene polinomio característico Φ₁⁴Φ₂² y en los otros dos Φ₃²Φ₆. Es una conexión constructiva de las dos redes de partida, no una identificación con el 3-ciclo de A29.

## Modelo Narain y alcance

K sigue siendo primitivo: ninguna palabra no nula del pegado combinado puede estar soportada en un solo plano. Como en la construcción con K inicial, se pega su complemento a la derecha mediante la misma antiisometría discriminante. Los dos Γ′ son pares unimodulares; el giro es entero de orden 6 y satisface H1. I′=E₆(2), de determinante 192 y factores invariantes (2,2,2,2,2,6). El tetracódigo tiene una línea que se anula en cada marca, mientras que la repetición no tiene ninguna palabra no nula que se anule ahí. De ahí que las cuatro marcas den D₁=9 a nivel de red. Esto no demuestra que todas las permutaciones de marcas extiendan al centralizador de w ni al CFT.

El cribado exacto da 80 cosets quirales de shift en cada vecino. En el primer coset de cada base calculada, el motor obtiene 9 pesos de familia con multiplicidades por sector, N=1, sin taquiones y con el control de anomalías satisfecho. Los dos casos dan 38 vectores de carga I nula; el primer caso tiene además cuatro de norma de carga 1. Los cosets se eligieron de forma independiente, por lo que la diferencia no prueba inequivalencia de los vecinos. El cálculo no da tres familias del Modelo Estándar; muestra en qué punto se gana el tetracódigo y se pierde D₁=3.

~~~sh
PYTHONPATH=<pin-opus>/src:<pin-opus>/tests OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_two_codes_ternary_neighbor.py --spectrum
~~~
