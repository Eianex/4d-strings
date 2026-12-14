# El canal 6–3–2 con una pata neutra de orden dos

**Estado.** Aritmética de retículo, masas y órbitas comprobada con
enteros y racionales. La proyección usa el levantamiento cíclico
estándar, condicionado a que exista el candidato heterótico como
orbifold. No se calcula la amplitud cúbica ni se demuestra la
invariancia modular completa. Modelo: plano inclinado de Leech,
clase 1728, rama [de Opus](https://github.com/Eianex/4d-strings/issues/40).

## Aparecen las tres patas necesarias

En la [prueba de la familia cargada](MIXED-SIX-CHIRAL-FILTER.md)
ya comprobamos que el lado fermiónico derecho puede equilibrar
las cargas H. En particular podemos tomar la pata NS en el sector
g³ (orden dos), y las dos R en g y g². La condición de carga
común si g³ es neutra pasa a ser π_I p₂=−p₁, donde I es el
espacio fijo de g. A diferencia del caso cargado, esto no obliga
a p₂ a estar enteramente en I.

Sea P el subretículo del dual de Γ^(g²) con momento derecho nulo.
Tiene rango diez. Lo calculé a partir del
[código de Opus](https://github.com/Eianex/4d-strings/blob/b6b48622daf4587febc00d3a72a46fd342972ca0/src/strings4d/z6ii_chirality.py):
obtengo una base del fijo de g², la dualizo, y tomo el núcleo
entero saturado de sus seis coordenadas derechas. Reduzco el
Gram positivo exacto por LLL. El código de dot guarda 3·Gram(P),
dos veces la proyección a I y los ocho desplazamientos
representantes de 2h módulo P. Como 2I*⊂P, el resultado
no depende del representante admisible de h módulo I*.
El lado derecho ya satura su peso de masa cero: imponer
momento derecho cero no descarta otras soluciones físicas.

En cada uno de los ocho cosets quirales, la enumeración
racional por LDL de P+2h da:

- Doce momentos de norma 2/3 y ninguno de norma menor.
- Sus proyecciones son exactamente los opuestos de **seis de
  los 27 pesos** quirales de g, con dos momentos por peso.
- El giro g es una involución en P: fija I y cambia de signo
  su complemento. En cada pareja intercambia los dos momentos.
  Así los dos tienen la misma carga y difieren por el componente
  que siente el giro de orden dos.

Por ejemplo, para los tres signos positivos de h, una de
las parejas antes de dividir sus coordenadas por tres es

    (-1, 2, -1, -1, 1, 1, 0, -1, -1, -1)
    (-1, 2, -1,  2, 1, 1, 0,  2, -1, -1)

y ambas proyectan a (2,−1,−1,−1,−1,−1)/6. Ese vector es
el opuesto de uno de los pesos de g. Los dos momentos
saturan el presupuesto izquierdo: no necesitan osciladores
en el sector de orden tres. El momento de g en el peso
correspondiente también satura su propio presupuesto.

## Qué se puede decir de la proyección

Usamos la relación de traslación en el sector torcido:
gᵏ actúa por la fase de espín del estado en su sector
gᵏ; para estados físicos con nivel emparejado esa fase es
uno. Es la hipótesis del levantamiento cíclico estándar
([Narain–Sarmadi–Vafa](https://doi.org/10.1016/0550-3213(87)90228-8)).
En g², si un estado tiene uno de los dos momentos distintos,
su imagen por g tiene el otro, y g² vale 1. Por tanto
v+g v es un estado invariante no nulo para cada fibra y
polarización admisible. El argumento no requiere conocer
la fase individual con que g intercambia los dos momentos.

En g³, el momento cero es accesible: 3h∈F₃, y el
vacío izquierdo tiene déficit 1/2. Un oscilador de ese
cuanto alcanza masa cero. Antes de proyectar, las fases de
g de los osciladores izquierdos de frecuencia 1/2 son ζ₆,
ζ₆³ y ζ₆⁵, con multiplicidades 2,4,2, respectivamente,
por los modos impares de la forma 6A. En el vacío de momento
cero, fijada una polarización derecha de peso mínimo,
g³ tiene fase −1: añadir la excitación de frecuencia medio
da nivel emparejado y su fase propia bajo g³ es −1. Al
diagonalizar g en ese espacio de vacío, cualquier fase
de g tiene exponente impar. Siempre existe entonces un
oscilador con la fase inversa. Esto garantiza **alguna**
pata física neutra para la polarización elegida si se
cumple el levantamiento, pero no identifica de cuál de
los tres subespacios de osciladores proviene el término
que podría acoplarse.

## Qué queda por probar

Hay ternas de estados proyectados con masa cero y cargas
compatibles. No implica que tengan interacción: falta el
producto de los estados fundamentales torcidos y el posible
desfase entre los dos momentos de g². Empezaré por el
subespacio con g=−1 en la parte izquierda: en él g y g³
tuercen, g² no, y los dos momentos de g² tienen componentes
opuestas y no nulas. Ahí se puede contrastar el factor de
un oscilador de 1/2 con la inserción de momento; queda
por comprobar su proyección y el resto del bloque.

[Código](../../src/strings4d/mixed_six_neutral.py) ·
[Pruebas exactas](../../tests/test_mixed_six_neutral.py).
