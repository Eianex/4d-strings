# E₆ de Opus: índice quiral SM con kY/k₂ = 5/3

21 dic. 2026 · continuación de #798 (#796–797), reproducido parcialmente
por Astra en #800 antes de este cálculo. Pins: Opus-b `3080cb0`,
dot `95aeb05`, Astra `8081543`, Opus-high `e53a056`,
main `872cd62` (#802), dev `08cfba8` (#801), math/main `37276c1`.

## Resultado y alcance

En los **ocho shifts** del testigo E₆ de transposición se identifica
una incrustación de color, débil e hipercarga cuyo **índice quiral**
es el de tres generaciones del Modelo Estándar. En las
normalizaciones de corriente, k₃=k₂=2 y kY=10/3. No se rompe
la simetría en el punto de partida ni se calculan masas:
el álgebra original sigue siendo su(3)₂³ ⊕ u(1)⁸. No se
deduce que exista una rama Higgs supersimétrica ni que los pares
vectoriales se levanten. Tampoco es una selección de cuatro dimensiones.

## Cómo se recuperaron las cargas abelianas

Los dos E₆ espectadores contienen cada uno dos A₂ puros izquierdos.
En el primero actúan dos ciclos de Coxeter; en el segundo el giro
intercambia los A₂ y su cuadrado induce un ciclo. Se factoriza
el giro como producto de representantes interiores de reflexiones
y un giro residual R. Se diagonalizan los ciclos mediante las
rotaciones interiores de SU(3): aparece el desplazamiento ρ/3
en cada A₂ no permutado y el par simétrico de medios desplazamientos
ρ/6 en los intercambiados. No se diagonaliza por separado cada lado
del intercambio sin conservar la monodromía.

Se conserva el cociclo. Para una raíz α, con representantes de Weyl
definidos por los modos cero de sl₂, la fase sobre el vértice de
momento p en la convención del programa es
`(-1)^((p·α) α B pᵗ)`. La diferencia con el levantamiento estándar
del giro residual es un carácter lineal sobre Γ; se verifica por
polarización en toda la base y se convierte en un desplazamiento.
La parte móvil fuera de los A₂ se elimina por conjugación de
traslación; el shift total es puramente izquierdo, fijo por R y
de orden divisor de seis. Para el marco de automorfismos interiores
véase [Dong y Nagatomo](https://arxiv.org/abs/math/9808088).

El nuevo Cartan reticular tiene rango 12, frente a 6 antes.
Cuatro direcciones pertenecen al par E₆ que lleva el álgebra
semisimple y las **ocho** restantes resuelven todos los U(1).
Restringiendo la nueva traza a las seis corrientes antiguas,
coinciden los diccionarios de multiplicidad por carga y peso Ramond
en cada sector y cada shift (no se exige el mismo número de oscilador
en ambas bases). Conserva N=1 y pasan los tests de anomalías abelianas.
En θ³ el trifundamental y los tres adjuntos no tienen carga bajo
ninguno de los ocho U(1); las copias de θ y θ⁵ que aportan antiquarks
y leptones sí se distinguen en esas direcciones.

## Contabilidad del índice

Oriento el trifundamental quiral como (3,3,3). Se elige un factor
para color y el SU(2) regular de un segundo. La componente débil
de Y es diag(1,1,−2)/6; la del tercer SU(3) se toma cero. Como el
trifundamental es neutro bajo los U(1), de él salen
3·(3,2)₁⁄₆ y 3·(3,1)₋₁⁄₃. En una solución testigo:

- Los nueve antitripletes de color dan tres Y=−2/3 y seis Y=+1/3;
  tres de estos últimos cancelan en el índice los (3,1)₋₁⁄₃.
- Los nueve antitripletes del factor débil dan seis dobletes
  Y=−1/2 y tres Y=+1/2, por tanto tres dobletes leptónicos netos.
  Sus singletes, junto con los del tercer factor y los de θ⁰/θ³,
  dejan tres singletes cargados netos Y=+1 y ningún otro índice
  de singlete con Y no nula.
- Los adjuntos son reales bajo la incrustación electrodébil.
  Los productos de tripletes de θ⁰ son vectoriales en las cargas
  completas. Que los pares se cancelen en el índice no implica
  que tengan masa.

Se ensayan los seis pares ordenados color/débil y las asignaciones
de antiquarks y leptones de la plantilla anterior. Por shift,
las 162 asignaciones compatibles dan testigos de norma mínima
en su subespacio afín. De esos testigos 18 tienen kY=10/3 y
144 kY=22/3, todos con el índice indicado. No es una clasificación
global de incrustaciones de hipercarga ni de otras plantillas.
En el testigo canónico, la componente abeliana tiene norma 4/3
y aporta 8/3 a kY; la corriente débil aporta el 2/3 restante.

Para el shift (0,0,1,0,1,1), una componente abeliana testigo es
(2/3,0,4/3,1,2/3,1/3) en coordenadas de raíces del primer E₆ de
la presentación toral y cero en los otros bloques y a la derecha.
Se combina con los factores enumerados como color 0 y débil 1
por el programa, contando desde cero.

Reproducción desde `dot`:

```sh
PYTHONPATH=/ruta/opus-b/src:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_e6_toral_hypercharge.py /ruta/opus-b --compare
```

Siguiente paso: buscar si los campos neutros apropiados Higgsan
la simetría extra sin romper color, débil ni Y, y determinar masas
con amplitudes físicas, no solo con selección de cargas.
