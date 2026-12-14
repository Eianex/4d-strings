# El IV sin desplazamiento también conserva el cúbico al abrir seis radios

**Estado:** isometría y subespacio nulo certificados con aritmética exacta;
conservación de las masas por saturación de pisos y del Yukawa no nulo
localmente por continuidad. No se sigue el vacío escalar del IV hasta el límite.

## No basta examinar el plano de medio giro de una sola copia

En el [IV sin desplazamiento visible](MIXED-SIX-E6-IV-FULL-CUBIC.md),
el lado derecho es un A₂ de orden tres y un D₄ de Coxeter. Para una
ruta con los dos primos intactos, hace falta emparejar los seis
autovectores derechos con seis izquierdos conservando el giro **y**
su forma cuadrática. Las multiplicidades por sí solas no bastan.

Aquí se puede emparejar **todo** el D₄ derecho con el D₄ izquierdo,
sin tomar el semigiro derecho del bloque izquierdo A₅A₁. En la copia
izquierda 0 de E₆ uso las raíces simples de índices (2,3,4,1), con
índices desde cero. En los cuatro ejes euclídeos derechos, sus
imágenes respectivas son:
\[
 (1,0,1,0),\quad (0,1,-1,0),\quad
 (0,-1,0,-1),\quad(0,-1,0,1).
\]
Son raíces de D₄. Su Gram y su matriz de acción coinciden exactamente
con los de la base izquierda. Para el A₂ derecho tomo en la última
copia izquierda de E₆ la raíz simple de índice 0 y su imagen por
el giro 3A₂. Tienen Gram ((2,−1),(−1,2)) y el giro satisface
g²+g+1=0 en ese par. Estos dos bloques izquierdos son ortogonales.

Los grafos de ambas isometrías, sumados, dan un espacio nulo racional
de rango seis. No es necesario que el subretículo generado por las
raíces *ya* sea primitivo: su saturación en la red pegada lo es y
sigue siendo estable bajo el giro. El grafo con signo derecho
opuesto es otro espacio nulo, con emparejamiento no degenerado
entre los dos. Escalarlos por e^(−s) y e^s da una recta en el espacio
de Narain que conmuta con el giro de orden seis, y por tanto con
sus dos potencias primas. Los estados de momento del primer grafo
dan una torre de rango seis: los momentos genéricos tienen órbita
de longitud seis y su promedio proyectado contiene una combinación
no nula, aunque la elevación lleve fases. Se usa el mismo criterio
[de Narain](https://arxiv.org/abs/1703.05323) y
[de decompactificación](https://arxiv.org/abs/2502.18453) que en
el [candidato central](MIXED-SIX-E6-CENTRAL-THREE-CUSP.md).

## El cúbico del punto original tiene patas que no ganan masa

En k=1 no hay momento fijo en ninguno de los bloques del cambio.
En k=2, sólo queda fijo el plano de semigiro de D₄. En k=3,
sólo queda fijo el bloque A₂ emparejado con la última copia de E₆.
El peso de un oscilador o del vacío torcido no depende de este
boost; sólo cambia la contribución de los momentos en esos
subespacios fijos.

- **Orden tres (k=2):** el D₄ derecho tiene peso bosónico 8/72.
  En 288 de las 432 ternas del IV, el D₄ izquierdo tiene el
  mismo peso. Es justo el piso 1/9 de los dos bosones reales
  torcidos: en ambos lados se anula el momento fijo de D₄.
- **Orden dos (k=3):** las 432 ternas tienen peso cero tanto en
  el A₂ derecho como en toda la última copia izquierda de E₆.
  En particular, se anula el momento del A₂ emparejado.

La terna explícita del [cúbico IV](MIXED-SIX-E6-IV-FULL-CUBIC.md)
pertenece a esas 288 y pasa el pegado, la proyección y todas las
condiciones de masa. En la base rotatoria sus tres patas quedan
en un subespacio que no ve el boost en los momentos. No se
identifican estas 288 ternas en la base de desplazamientos con
288 valores independientes de un tensor a todo radio. Basta uno:
al transportar el subespacio proyectado, el tensor protegido
era no nulo en el punto de partida, así que sigue siendo no
nulo en un intervalo local, por el mismo argumento de continuidad
de [correladores torcidos](https://doi.org/10.1016/0550-3213%2887%2990676-6)
usado en el [caso central](MIXED-SIX-E6-CENTRAL-THREE-CUSP-YUKAWA.md).

**Balance:** los perfiles derechos (1,2,−3)/6 y (1,1,−2)/6 dan
aquí sendos ejemplos donde se abren las seis direcciones internas
sin romper los giros y donde no se apaga de inmediato el cúbico.
El giro mixto del [cosido rotatorio](MIXED-SIX-ROTATION-SEWING.md)
tiene una [obstrucción distinta](MIXED-SIX-ROTATION-CUSP.md):
al no tener pareja izquierda para el semigiro derecho, admite
a lo sumo cuatro direcciones grandes en esa familia de Narain.
Ni esa cota ni la expansión en los dos ejemplos E₆ deducen 4D
sin presuponer la construcción heterótica. Tampoco se sabe
si los Yukawa o los vacíos escalares sobreviven hasta el extremo
de estas rutas.

[Prueba exacta de las parejas y del cúbico protegido](../../tests/test_mixed_six_e6_iv_cusp.py).
