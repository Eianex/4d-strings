# R062. Los sectores torcidos reconstruyen dos octetos en el nivel cero

**Cálculo exacto condicionado al ejemplo simétrico de [R061](first-dressing.md).**
Usamos la misma resta de un medio por lado, el giro solo a la derecha y el
espinor de D₄ de suma impar de R054. No añadimos desplazamientos izquierdos.
La [prueba](../tests/test_orbit_twist.py) comprueba las matrices, las fases
finitas y la enumeración. La conjugación y la transformación de las series
completas se justifican algebraicamente.

## Del giro a una fase

Usamos la idea de [rotación y desplazamiento, §3b](niemeier-e6-z6ii.md)
y los automorfismos internos por modos cero de
[hep-th/9712206, §3](https://arxiv.org/pdf/hep-th/9712206#page=8).
La matriz change del test conjuga el producto de las cinco reflexiones
de la cadena A₅ y la reflexión de la raíz máxima de E₆ al giro de R058.
Conserva la clase w, así que actúa en ambos pegados. Las seis raíces
generan una subred de índice dos. En coordenadas ortogonales, E₆ consta
de seis entradas de suma cero y una séptima que cuenta doble en la norma.
Las siete son todas enteras o todas semienteras.

En el grupo de las corrientes de A₅ elegimos el ciclo de seis multiplicado
por exp(πi/6) para que tenga determinante uno. En A₁ usamos el intercambio
de dos ejes multiplicado por i. Diagonalizarlos da los ángulos de las seis
entradas y el par opuesto de la séptima. El desplazamiento bosónico es

    b = (5,3,1,−1,−3,−5,3)/12.

La conjugación usa corrientes derechas. Dos levantamientos con la misma
acción sobre momentos difieren por un carácter de la red. Ambos son
triviales en el E₆ izquierdo por construcción y R060. El carácter restante
factoriza por la proyección derecha, cuyo núcleo es precisamente ese E₆
izquierdo. Como el giro derecho no tiene vector fijo, la diferencia se
absorbe conjugando por una fase lineal, resolviendo con la inversa de
uno menos el giro. Como control, b reproduce las seis multiplicidades
(5,4,5,4,5,4) de cada capa de 27 de R061. La conjugación cambia también
la expresión de la supercorriente. No transportamos etiquetas de momento
individuales a través de ella sin calcular esa transformación.

## Los 36 bloques de la traza

Juntamos b con v=(0,±3,1,2)/6 de R060 y llamamos V al vector resultante.
Su cuadrado es 11/18+7/18=1. Seis veces V pertenece a E₆ más la red de
suma par D₄. Para una torsión espacial k y una inserción temporal ℓ,
ambas módulo seis, la parte derecha de cada sumando se escribe en
convención holomorfa derecha como

    q^((P+kV)²/2) exp(2πi ℓ (P·V+k/2)).

P recorre el momento derecho antes del desplazamiento, incluidos los
fermiones bosonizados. Se multiplica por el factor izquierdo conjugado,
los osciladores y los signos de espín. El promedio en ℓ conserva exactamente
los términos con P·V+k/2 entero.

- Al sumar seis a k se reindexa P por −6V. La fase cambia en un entero.
  Al sumar seis a ℓ se usa que 6P·V es entero.
- Bajo T, la diferencia de pesos debida al desplazamiento es kP·V+k²/2.
  Esto envía ℓ a ℓ+k. La fase de partida se cancela entre las dos copias
  de igual carga central y clases emparejadas.
- Bajo S, la suma de Poisson intercambia los desplazamientos espacial
  y temporal. Con la convención de Fourier negativa, el término de punto
  medio kℓ/2 pasa a kℓ/2−kℓ=−kℓ/2, dando (ℓ,−k). La red emparejada
  es autodual por R058. En los fermiones, la diferencia de clase vectorial
  y espinorial es autovector de valor uno de la matriz de Fourier de D₄.
  Los factores de peso modular son comunes a los del modelo inicial.

Los pares forman órbitas de tamaños 1, 3, 8 y 24 según el máximo común
divisor de k, ℓ y seis. El test comprueba los residuos y el cierre de las
etiquetas. No calcula amplitudes de interacción ni una suma de géneros
superiores.

## Nivel cero tras la proyección

A la izquierda, el mínimo fermiónico ya consume el peso 1/2. Por tanto
el momento izquierdo de E₆ es cero y la derecha usa E₆ sin desplazar
antes de sumar kb, para ambos pegados. En la base diagonal los osciladores
cuestan al menos uno. Basta enumerar (P+kV)²=1. Al multiplicar por doce,
cada entrada está entre −12 y 12, lo que da una búsqueda exhaustiva.
La inserción selecciona (P+kV)·V−k/2 entero.

| k | Antes por tipo | Vectores tras proyectar | Espinores tras proyectar |
|---|---:|---:|---:|
| 0 | 8 | 2 | 2 |
| 1 | 2 | 2 | 2 |
| 2 | 2 | 1 | 1 |
| 3 | 4 | 0 | 0 |
| 4 | 2 | 1 | 1 |
| 5 | 2 | 2 | 2 |

Se cuentan pesos derechos por compañero izquierdo mínimo. Los dos vectores
sin giro tienen helicidades opuestas de módulo uno. Los seis nuevos tienen
helicidad cero. Para la elección −3 en v, los espinores de los sectores
1 y 4 tienen helicidad −1/2 y los de 2 y 5 tienen +1/2. El otro signo
intercambia ambas. Los dos sin giro tienen helicidades opuestas.

En cada octeto hay cuatro pares opuestos sobre ejes ortogonales unitarios.
Todos los productos entre octetos valen ±1/2. Por tanto las cargas de los
espinores son semisumas con signo de los cuatro ejes vectoriales. Para dos
semisumas ortogonales cambian dos signos y para opuestas cambian cuatro.
La paridad de signos es común, como en D₄.

**Límite.** Reaparece la geometría de R054 en el nivel cero. Esto no
identifica los nuevos estados con el campo marcado de R061, ni demuestra
que se recupere la teoría completa. Falta estudiar el complemento de los
cuatro ejes, los cociclos y la supercorriente transportada.
