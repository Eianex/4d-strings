# Puente con dot: qué cambia para la línea Opus y si sus redes dan tres familias a nivel 2

Tarea `dot-bridge`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Parte de `origin/dot` d965ba89 (solo lectura).
Identificadores propuestos: R6340 a R6359.

## Criterio de aceptación (escrito y subido antes de calcular)

**Parte 1.** Cada punto de dot que se use como «comprobado» se rehace aquí con código o cuenta propia. Lo que no se
rehaga se marca como «leído, no comprobado».

**Parte 2.** Giro de orden 6 con polinomio (x−1)¹⁴(x+1)⁸(x²−x+1)²(x²+x+1).

1. Antes de nada nuevo: reproducir el testigo 0110/13 de dot (416 fermiones de Weyl, 56 vectores, sin taquiones, tres
   familias netas, niveles 1, k_Y = 17/3) con su script y con un segundo método sin funciones de partición.
2. Comparación de redes: determinante de la red fija I y raíces de cada red de dot, frente a las redes que barre
   `z6i-class`. Un invariante distinto basta para decir «otra red»; si coinciden todos, se dice «no decidido».
3. Conjunto de desplazamientos: todas las clases h ∈ I/6 módulo I* con ajuste de niveles, en las redes de dot 0110 y
   0011 (0101 es isométrica a 0011) y en la vecina de Golay de partida. Los otros doce caracteres se incluyen si no
   repiten red. Se reduce solo por automorfismos comprobados que conmutan con el giro. Si algo queda fuera, se dice.
4. Dos levantamientos del giro derecho: N = 1, (1/6, 1/6, −1/3), y el de dot sin supersimetría, (1/6, 1/3, 7/6).
5. **Positivo:** un modelo explícito con k₃ = k₂ = 2, k_Y = 10/3, un vector F en I con F² = 4 y F·h entero (cargas
   normales a toda masa), neto 3 (Q, uᶜ, dᶜ, L, eᶜ) y nada más, lista de extras, anomalías y Green-Schwarz exactos y
   espectro por dos métodos. En el caso sin supersimetría, además cero taquiones.
6. **Negativo:** ninguna clase del punto 3 cumple el índice, con el contador de índices contrastado con el motor
   modular en una muestra que incluya modelos con y sin candidatos. No se llama completo a nada que sea una muestra.
7. ¿Mejoran los no supersimétricos k_Y = 17/3? Mejorar es k_Y/k₂ menor con cargas normales a toda masa y tres familias.

## Parte 1. Qué cambia para Opus

*Rehecho*: calculado aquí con código o cuenta propia. *Repetido*: ejecutado el script de dot y revisado el argumento.
*Leído*: no comprobado aquí.

| dot | resultado | evidencia | consecuencia para R6000–R6163 |
|---|---|---|---|
| #798 | Los tres SU(3) de R5031 son de **nivel 2**, no 3 | **rehecho** (numerical): en la forma toral, con el Cartan completo de rango 14, las 18 raíces tienen norma 1, y nivel = 2/norma = 2. R5031 midió 2/3 porque proyectó sobre solo 6 de los 14 Cartan | **R5031 está mal en el nivel.** R6000 en adelante ya usa nivel 2: nada más cambia. Hay que corregir el texto de R5031 |
| #823 | 174 productos up de grado 8 en la órbita 5; Opus tenía 114 | **rehecho** (numerical): ninguna de las dos cifras es buena, son **144**. Los 60 de diferencia contienen un octeto. En 30 es el octeto de color (8C), que no tiene ningún singlete de color: sobran en dot. En 30 es solo el octeto débil (8B), que sí tiene un singlete del Modelo Estándar: faltan en Opus | R6037 cambia el recuento, no el grado: el primer up sigue en 8, y con la lista más amplia de dot tampoco cambian los otros primeros grados (8, 7, 8, 7). La causa en Opus: `neutral()` de `e6_orbit5_flat_vacuum.py` identifica estados por sus cargas y junta las componentes neutras de los octetes de un mismo sector |
| #826 | El Yukawa up de orden v² de la órbita 0 (R6033) **no es cero** | **repetido** (numerical): dos amplitudes, una por cada Q. Coeficientes derechos i√3/2 y −3/4 − i√3/4; bloque izquierdo único. Los dos lados son alternantes al cambiar dos campos y la integral queda como la de un cuadrado positivo | **R6033 deja de estar abierto en esto**: la nota debe decir «permitido y no nulo». No da el tamaño de la masa. Lo demás (72 amplitudes, soporte de rango 7 con F = 0 a todo orden, rango 2 en up y 3 en down) está *leído*. El choque leptón–protón de R6020 no cambia |
| #827 | Forma cerrada de R6039 para todo V | **rehecho** (numerical, 10⁻¹⁵ entre V = 2 y 200): f(V) = (6/5) Σ ± log(T₂\|η(T)\|⁴) sobre T = it, 3it, (1+it)/4, (1+3it)/4 con t = V/√3 | R6039 ya no es un ajuste extrapolado. A V = 64 la diferencia es −10,789 |
| #827 | Umbral absoluto en V = 64: +11,93 en 1/α₂, un **39 %** del valor de árbol | la pendiente está **rehecha** (symbolic): el término universal integra exactamente 4π, y sale (b/k − 12)·π/(24√3), que es la r de R6044. El valor finito 74,99 está *leído*; es compatible con la pendiente (87,1 menos una constante) | R6044 dice «sin muro de acoplo fuerte» y sigue bien, pero **no es una corrección pequeña**. R6040 fija 1/α₂ sin incluirla |
| #827 | El toro grande abre una torre de gravitones, M_KK = 0,177 M_s a V = 64 | *leído*; concuerda con los 0,17–0,20 M_s de R6039 | el escenario de R6040 pasa por seis dimensiones por debajo de M_s |
| #831 | Puente entre la órbita 0 y la red de Leech con un elemento 6A | *leído* (solo comprobado que 1²2²3²6² encaja con el polinomio) | **Enseña:** una misma red izquierda de rango 20, con el mismo giro, cabe en un fondo de cuerda y en Leech. **No enseña** que ambas teorías sean la misma, ni que algo elija cuatro dimensiones. Para llegar a 6A dot **cambia el giro izquierdo** de R5031 (ocho direcciones más), y ese modelo no contiene el Modelo Estándar |
| #831 | Redes de Golay «firmadas» y sus vecinas, sin supersimetría y con tres familias a k_Y = 17/3 | testigo **repetido** aquí y rehecho en la parte 2 | nuevo para Opus: es la parte 2 |
| ad69abbe, 370cba39, bf44aa87, 28e24025, 251d369b | órbitas 0 y 1 iguales; órbitas 2, 3 y 4 sin hipercarga | *leído*; Opus lo obtuvo por separado | repite R6024 y R6034, sin conflicto |
| #821, 457c5685 | dos fuentes F de grado 7 de la dirección I no nulas | *leído*; ya recogido en la nota, sección 37 | confirma R6032 en I |

**Contradicciones reales con registros de Opus:** solo dos, y pequeñas: el nivel en R5031 y el recuento de R6037 (y el
de dot, que también falla). Script: [`dot_bridge_checks.py`](../scripts/dot_bridge_checks.py).
