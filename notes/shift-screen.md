# R065. Cuándo desaparecen las seis direcciones reconstruidas

**Cálculo exacto** en el ejemplo transversal simétrico de
[R062](shift-traces.md). Conservamos el giro derecho y añadimos una
traslación izquierda de E₆. Contamos campos de materia con momento
izquierdo bosónico nulo. La [prueba](../tests/test_orbit_twist.py)
considera los dos pegados y los dos signos del levantamiento espinorial.

## Primero, el descenso sin traslación izquierda

Escribimos la supercorriente interna de [R064](current-signs.md) como
G = Σ ψᵢ Jᵢ con índices ±1, ±2, ±3. El fermión ψᵢ lleva una unidad
con signo sobre el eje correspondiente. El producto con ψⱼ tiene polo
simple solo si i=−j. El signo es positivo porque el cociclo de los ejes
unitarios tiene diagonal nula. Las raíces de Jᵢ son perpendiculares a
esos ejes. Por tanto el residuo de G con ψⱼ es J₋ⱼ, sin polo superior.
Este residuo es el descenso del peso 1/2 al peso uno.

En el lado izquierdo libre se realiza la misma operación con los seis
fermiones internos. Los productos de pesos (1/2,1/2) dan así los de
pesos (1,1). La matriz de polos dobles de los descendientes derechos
es la permutación que intercambia índices opuestos. Su producto tensorial
con la identidad izquierda tiene rango 36. Esta es una prueba de independencia
en la teoría de materia, previa a cualquier conclusión sobre módulos físicos.

## Condición de clase y condición de fase

Sea L la red de raíces E₆ y L* su dual. Elegimos A=a/6 con a en L,
módulo sumar elementos de L a A. Hay seis opciones por coordenada simple.
Usamos la convención derecha positiva de R062. El cuadrado de la traslación
completa es V²−A², con V²=1. La periodicidad de la fase de punto medio
exige 6(1−A²)/2 entero, equivalente a a² divisible por 12.

En el sector k el momento izquierdo final debe ser cero. El momento
anterior al desplazamiento es entonces −kA. Esta condición es necesaria
también para un estado de nivel cero en la clase vectorial izquierda,
pues su fermión mínimo consume ya todo el peso disponible. Hay dos filtros.

1. Debe cumplirse −kA en L*. Su clase c se determina por −ka = 6cw
   módulo 6L, donde w genera L*/L como en R056. La clase derecha es
   c o −c según el pegado. El **orden efectivo** m es el menor entero
   positivo con mA en L*. Solo entran múltiplos de m.
2. En la fase del generador, el lado izquierdo aporta
   −(−kA)·A−kA²/2 = kA²/2. Si j es la fase derecha en sextos, se exige
   j + k a²/12 = 0 módulo seis. Cambiar a por a+6u cambia el segundo
   término en k(a·u+3u²), múltiplo de seis cuando kA está en L* y L es par.

Contamos los pesos derechos de cuadrado uno en la clase vectorial con
helicidad externa cero. En la base de R062 no caben osciladores de coste
entero positivo. En coordenadas multiplicadas por doce, el desplazamiento
adicional de clase c en las primeras seis entradas es c veces
(4,4,−8,4,4,−8). El resto de la enumeración es el de R062.

## Barrido completo

El orden ordinario n es el menor entero positivo con nA en L. De 46 656
residuos, 6 804 cumplen la condición de nivel. No dividimos por simetrías.

| n | m | Residuos | Vectores internos por sector, de 0 a 5 | Total |
|---|---|---:|---|---:|
| 1 | 1 | 1 | 0, 2, 1, 0, 1, 2 | 6 |
| 3 | 1 | 2 | 0, 2, 1, 0, 1, 2 | 6 |
| 2 | 2 | 27 | 0, 0, 1, 0, 1, 0 | 2 |
| 6 | 2 | 54 | 0, 0, 1, 0, 1, 0 | 2 |
| 3 | 3 | 240 | 0, 0, 0, 0, 0, 0 | 0 |
| 6 | 6 | 6480 | 0, 0, 0, 0, 0, 0 | 0 |

Para m=3 todavía entra el sector tres por clase. Sus cuatro candidatos
tienen fases dos o cuatro en sextos. Como a es el doble de una raíz o de
otro vector de L, a²/12 es par cuando es entero. La corrección del sector
tres es entonces cero módulo seis. Ninguno pasa. Para m=6 no entra ningún
sector torcido. Un ejemplo de este último caso es a=(0,0,1,2,3,0) en la
base simple de R058, con a²=12.

El recuento espinorial derecho da los mismos números más dos pesos en
el sector cero. La independencia del pegado y del signo se comprueba
en cada residuo. Los 6 720 casos sin vectores internos eliminan esta
fuente de productos de materia. No son 6 720 teorías inequivalentes.
No se han excluido otros tipos de deformación ni identificado familias
quirales. En particular, el criterio de momento izquierdo nulo no cubre
todos los campos de peso uno de una izquierda heterótica.
