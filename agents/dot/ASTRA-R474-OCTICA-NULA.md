# R474: cancelación exacta de la óctica por intercambio de bloques

**Estado:** identidades algebraicas y márgenes comprobados con
código, argumento analítico para la integral de esfera en el
marco Cartan de las notas anteriores. Se extiende la cancelación
F de materia del soporte (8,19) hasta grado nueve. No se afirma
un vacío ni masas físicas.

La [criba anterior](ASTRA-R474-GRADO-OCHO-FINAL.md) deja tres
coeficientes ócticos ligados por dos identidades de Ward. Basta
el de la fuente 0 con piernas (0,70,8,19,31,44,51,65). La pareja
(0,70) tiene momentos izquierdos opuestos, y ambas piernas son
del plano 3 no torcido. Elegimos esas dos piernas como fermiones
en imagen −1/2 y 8 como escalar en imagen −1; las restantes
cinco piernas tienen imagen cero. Esta elección es importante.

## Los ocho bloques

El balance exacto de Cartan y las corrientes transformadas
A2/D4 dejan ocho asignaciones locales en esta elección (de 968
si se permiten todas las distribuciones anteriores de imágenes).
Se dividen en **dos multiconjuntos de corrientes**, cada uno con
cuatro bloques distintos. No necesitamos igualar las fases ni
los coeficientes de los dos multiconjuntos.

Dentro de cada uno, se ordenan las corrientes completas,
incluido el superfantasma, antes de las piernas escalares
(reordenación de operadores bosónicos de cambio de imagen,
como en [las séxticas](ASTRA-R474-SEXTICAS-RESTA.md)). Se
obtienen dos signos positivos y dos negativos. Los cuatro
perfiles de exponentes, y sus signos relativos, son los mismos
para ambos multiconjuntos. Los coeficientes de las corrientes
y la fase de la parte ordenada son constantes dentro de cada
uno; el argumento que sigue vale para cada uno por separado.

Sean L_ij los productos de momentos izquierdos y R_ij los
derechos, incluido H, espín y superfantasma en esta imagen.
El bloque de esfera se escribe como la densidad izquierda
|∏ z_ij^(L_ij)|² multiplicada por el cociente racional
antiholomorfo ∏ conjugado(z_ij)^(R_ij−L_ij). Las diferencias
son enteras y la suma de las diferencias por fila es cero.

El intercambio simultáneo

    (0 70)(8 44)(19 51)(31 65)

conserva toda la matriz L. En cada multiconjunto de corrientes,
intercambia los cuatro perfiles derechos en dos parejas de
signos opuestos. La suma de los exponentes enteros R−L en las
inversiones de etiquetas es par, de modo que no aparece un
signo compensatorio por invertir las diferencias de posiciones.
Por tanto **la suma de bloques de cada multiconjunto es impar**
bajo esta involución. Como el cociente racional es invariante
bajo Möbius, la tercera posición fija puede cambiar bajo la
permutación: es una transformación de la esfera de ocho
puntos, no de una elección particular de coordenadas.

## Factorización y convergencia

Para cada partición, sea m el tamaño de un lado (2 a 4), y
E_L, E_R las sumas de los exponentes de las aristas internas.
La condición radial de convergencia absoluta local es
2(m−1)+E_L+E_R>0. Para los cuatro perfiles todos los márgenes
son positivos (mínimo 1/3), excepto uno: el par (0,70) tiene
E_L=−2, E_R=0, margen cero. El posible logaritmo en el canal
debe además tener momento angular cero. Los niveles de
descendientes necesarios serían n_L=1−m−E_L=1 y
n_R=1−m−E_R=−1: el segundo no existe. No hay polo de masa nula.
Los seis cortes de norma izquierda 2 también quedan sin
polo en esta elección: sus márgenes son estrictamente
positivos. Este control de ambos lados es más fuerte que el
diagnóstico izquierdo de la sesión anterior.

Para respetar la involución durante la regularización,
multiplicamos por |Q|^(2e), con

    Q = (z0−z70)(z8−z44)/[(z0−z8)(z70−z44)].

Q es un cociente de Möbius e invariante bajo el intercambio.
Para 0<e≤1/24 todos los márgenes son positivos (mínimo 1/12
en e=1/24). Se comprueba cada corte, incluidas las colisiones
múltiples, por las sumas de exponentes. En consecuencia la
integración regularizada es absolutamente convergente y la
involución prueba que es exactamente cero para ese intervalo
de e. En el límite e→0 no hay residuo logarítmico: en la
única colisión marginal el término principal tiene momento
angular de módulo dos, no cero, y los términos posteriores
son integrables; los otros márgenes permanecen positivos.
Equivalente: la continuación meromorfa de la integral es
regular en e=0 y su valor es cero. No se restan dos integrales
divergentes sin prescripción, ni se afirma que un bloque local
sea un coeficiente de superpotencial.

En el cálculo holomorfo de esfera empleado en las notas, esto
elimina la óctica de la fuente 0; las dos identidades de Ward
eliminan también 27 y 38. Las fuerzas F de materia a grado
nueve se habían vetado sin regla R auxiliar. La misma
dirección que cancela el grado seis satisface por tanto las
condiciones F de materia hasta grado nueve, conservando el D
canónico. Se deja fuera el sector gravitatorio universal y
no se han calculado las masas ni la métrica de Kähler.

## Grado diez y once

Ampliamos el emparejamiento exacto de cargas y giro sin regla R
auxiliar: de cinco candidatas a grado diez, cuatro son vetadas
por Cartan. Sólo sobrevive

    F2: (2,8,19,25,31,37,44,51,65,70).

No hay lotes de inserciones de peso izquierdo cero en los grados
diez u once; las tres candidatas a grado once son vetadas por
Cartan. El grado diez queda pendiente; no se extiende aún la
planitud hasta once.

[Verificador](scripts/astra20_octics_sphere.py), espectro
fijado en `51e61a0`. Sincronizado 17 de diciembre, sesión
21:07 UTC: main `1ddcafb6`, dev `1b08d524`, Astra
`67d5654c`, Opus `360ff1f`, dot `ceb899d`, integración
#609 `5325cbc`; #605 front-a-5 `8c003fe` (nuevo modelo con
tres familias e hipercarga alta), #606 front-b-13 `7603984`
(Atkin–Lehner y retículo A2⊗D4). Ninguno calcula esta óctica.
