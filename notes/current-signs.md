# R064. Los signos de las seis corrientes reconstruidas

**Cálculo simbólico.** Usamos el desplazamiento de [R062](shift-traces.md)
y la extensión integral ordinaria de [R063](restored-lattice.md). Allí el
soporte de 40 términos daba un argumento condicionado. Aquí fijamos los
coeficientes en una base de Fourier, transportamos los signos y calculamos
directamente los polos para los dos levantamientos espinoriales.
[Prueba exacta](../tests/test_orbit_twist.py), función
`test_transported_current_poles`.

## De las diagonales a las raíces

En el bloque A₅ numeramos los seis ejes de 0 a 5. Sea ω=exp(2πi/6).
La matriz de Fourier tiene entradas ω^(ij)/√6. Al conjugar una diagonal
con entradas ω^(mj)/√6, la suma sobre j deja una matriz de permutación
cíclica dividida por √6. Elegimos el sentido de m para que el elemento
de fila i y columna j tenga fase (j−i)/6 en vueltas bajo el desplazamiento
bosónico. Se combina con el fermión de fase opuesta.

Los saltos ±1 y ±2 dan dos pares complejos. El salto tres es real y se
combina con la diagonal real de A₁, que en la base de Fourier intercambia
dos ejes con factor 1/√2. Para el plano de media vuelta escogemos como
corrientes conjugadas la suma y la diferencia de la primera corriente real
y la segunda multiplicada por la unidad imaginaria, todo dividido por √2.
Los coeficientes de matriz son así

- 1/√6 para los saltos de uno y dos en ambos sentidos,
- 1/√12 para el salto de tres,
- ±i/2 para las dos orientaciones fermiónicas del bloque A₁.

Esto fija una elección concreta de bases reales dentro de los planos.
En la convención de cociclo triangular inferior estricto de los ejes
auxiliares, la unidad matricial de raíz eᵢ−eⱼ lleva además signo negativo
si i>j. Se obtiene al multiplicar las exponenciales de eᵢ y −eⱼ. El
segundo eje auxiliar de A₁ se escribe invertido para representar su raíz
con dos entradas iguales como en R062. La inversión no cambia el signo
módulo dos.

## Dos cambios de cociclo

En las bases simples antigua y reconstruida usamos para E₆ la triangular
inferior de la matriz de Gram con diagonal sustituida por unos. Para los
cuatro ejes fermiónicos usamos unos estrictamente bajo la diagonal. Los
factores entre bloques son positivos. En cada etapa comparamos las dos
formas bilineales en una misma base.

1. De los ejes auxiliares al producto antiguo, restringiendo a A₅ más A₁
   y los cuatro ejes fermiónicos enteros.
2. Del producto antiguo al reconstruido, restringiendo al núcleo de la
   fase del desplazamiento en E₆ más los cuatro ejes enteros. Esta red
   incluye los momentos de la supercorriente, de paridad impar. Su
   determinante es 108, pues partimos de determinante tres e índice seis.

La diferencia D de las matrices de signos en cada restricción es simétrica
módulo dos. Para la fila de coordenadas enteras n, el cambio de base
multiplica la exponencial por (−1)^f, con

    f(n) = Σᵢ Dᵢᵢ nᵢ(nᵢ−1)/2 + Σᵢ>ⱼ Dᵢⱼ nᵢ nⱼ.

Al evaluar f(n+m)−f(n)−f(m) queda nDmᵀ módulo dos. Se preserva así el
producto, incluidos los signos diagonales. Esta construcción exhibe una
extensión compatible con los campos comunes. No clasifica todas las
posibles fases de una teoría cerrada.

## Comprobación de los productos

Cada uno de los 40 momentos se descompone en una unidad fermiónica interna
con signo y una raíz de la nueva E₆. Agrupamos por esa unidad y llamamos
Jᵢ al coeficiente de campo que la acompaña. Los índices son ±1, ±2, ±3.
Las tres parejas tienen respectivamente siete, seis y siete términos por
corriente. La prueba calcula los 36 productos ordenados de corrientes.

Para dos raíces opuestas se suman el polo doble y la corriente lineal
del polo simple. Para producto escalar −1 se suma la exponencial de la
raíz resultante en el polo simple. Las demás parejas son regulares.
Con los coeficientes transportados, todos los polos simples se anulan.
El polo doble vale uno si los índices son opuestos y cero en otro caso.
Las corrientes opuestas son adjuntas. Como control, al invertir el signo
de un término y de su adjunto se conserva la norma pero aparece un polo
simple entre corrientes distintas.

## Dónde reaparecen

El número de sector de un momento es el múltiplo del desplazamiento que
hay que restar para recuperar la red original ampliada por los fermiones.
Es único módulo seis. Las seis corrientes proceden de los sectores
1, 1, 2, 4, 5 y 5. Ninguna estaba entre las seis corrientes lineales
sin torsión de [R058](orbit-twist.md).

Al combinar las seis corrientes reales derechas con las seis izquierdas
del ejemplo simétrico se obtienen 36 productos independientes de pesos
(1,1). Su independencia se sigue de las normas de los polos dobles.
Son candidatos a deformaciones del modelo de materia. Para interpretarlos
como módulos físicos falta verificar la proyección completa y el descenso
desde los vértices físicos. El recuento no modifica R011 ni establece la
misma restauración para modelos heteróticos con desplazamiento izquierdo.
