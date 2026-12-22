# Cota a los dobletes de color en la órbita de repetición E₆

Corte del 22 dic. 01:07 UTC: dot `e0e4fa9`, main `872cd62`,
dev `08cfba8`, math/main `37276c1`, Astra `8081543`, Opus-b
`3080cb0`, Opus-high `c305d62`. Revisados #130, #605, #606 y #798;
R6018 investiga leptones y la simetría R del **otro** representante.
Aquí seguimos la órbita de repetición de 216 planos y sus dos grupos
de corrientes (ocho cosetos).

## Un SU(2) nativo no basta

En los cuatro cosetos que dan SU(2)₂³ en el par D₄, se pregunta si
**uno** de esos tres SU(2) puede ser la fuerza débil, con cualquier
inclusión de color en los otros factores. Una inclusión de SU(3)
no puede tener proyección no trivial a un SU(2), de modo que el color
debe vivir fuera del par permutado.

- **θ⁰:** las raíces madre puramente izquierdas tienen norma 2 y
  soporte en un solo bloque, y los osciladores de Cartan también.
  Esta proyección no crea una representación producto de bloques
  que eran independientes.
- **θ¹ y θ⁵:** en los ocho cosetos, las 27 cargas distintas tienen
  **cero** pasos entre ellas por las seis cargas de corriente del
  par D₄; lo mismo vale para el D₄ fijo. Ningún generador de raíz de
  esos factores puede actuar, ni su corchete con la raíz opuesta.
  Las familias de puntos fijos son singletes de esos factores.
- **θ³:** lectura exacta de la red dual fija, desplazada, antes de
  proyección. La energía izquierda disponible por encima del vacío es
  1/2 y los fermiones de masa cero tienen momento derecho cero
  (el vacío de Ramond ya satura el peso derecho). Particionando el
  momento por (D₄ fijo en el bloque 0, E₆ fijo en el bloque 1,
  D₄ intercambiados), las capas p_L²/2 son:

  | Energías en los tres soportes | Momentos |
  |---|---:|
  | (1/6, 0, 1/3) | 48 |
  | (1/2, 0, 0) | 24 |
  | (0, 1/2, 0) | 24 |
  | (0, 0, 1/2) | 24 |
  | (0, 0, 0) | 1 |

  En los 48 mixtos el producto con **todas** las raíces del D₄
  fijo es cero; no hay una representación de color en ese bloque.
  Las otras capas no mezclan momentos de bloques. Ninguna raíz madre
  es anti-invariante por θ³: todos los términos de corriente de raíz
  tienen carga no nula en la Cartan fija por θ³. Sus modos cero
  conservan la energía de su bloque y cambian esa carga. Un bloque
  con momento y excitación nulos no ofrece destino y es singlete
  semisimple. En la capa del origen solo cabe un oscilador de energía
  1/2 en un bloque. Por tanto **no hay materia de color y del par
  D₄ simultáneamente**, incluso antes de la proyección por θ. No se
  han identificado todas las representaciones dentro de cada bloque.

Queda θ² y su conjugado θ⁴. Aquí sí hay pasos: en cada uno de los
cuatro cosetos de SU(2)³, el espectro *proyectado* de cada sector
tiene seis cargas distintas de helicidad elegida con multiplicidad
tres. Cada una de las tres parejas de cargas de raíz del SU(2)
conecta **una sola arista** entre esas seis cargas. Las tres aristas
son disjuntas; no hay cadenas más largas. La proyección de la Cartan
inicial distingue los seis generadores de raíz de SU(2)³, aunque no
reconstruye toda su Cartan. Un doblete de un SU(2) dado debe tener
componentes en los dos extremos de su arista: máximo seis componentes
de Weyl por sector para ese SU(2). De ahí el límite grueso de **un
doblete de color (dimensión seis) por sector**, dos entre θ² y θ⁴.
Tres familias son imposibles para esa elección incluso antes de
restar el conjugado. No se afirma que se alcancen dos.

Esto no excluye tomar un SU(2) diagonal de dos o tres de los factores,
ni una diagonal que incluya otro factor simple. La naturaleza de
las etiquetas de color invisibles en θ²/θ⁴ sigue abierta.

## Otra obstrucción: lectura directa en los dos SU(3) del E₆ fijo

Se resuelve ahora el E₆ oculto a la Cartan reticular del giro. Los
dos ideales A₂ de dimensión ocho se separan por el operador de Killing
(autovalores 6,3 respectivamente). El turno anterior dio niveles 1,2.
Se construyen los espacios propios completos de θ en la adjunta
madre de E₆, con cociclo; el desplazamiento tiene producto cero con
todas las raíces de ese bloque en los ocho testigos. Los dos
Casimires, normalizados por el doble polo físico, actúan de modo
escalar en cada espacio:

| Fase θ | Dim | Casimir SU(3)₁ | Casimir SU(3)₂ | Tipo de representación (hasta conjugación) |
|---|---:|---:|---:|---|
| 1/6, 5/6 | 9 | 8/3 | 4/3 | (3,3) |
| 1/3, 2/3 | 18 | 8/3 | 10/3 | (3,6) |
| 1/2 | 8 | 0 | 3 | (1,8) |

Los dos Casimires se obtienen directamente de matrices de acción
por corchetes, no por ajuste de caracteres posibles. Las fases
conjugadas son representaciones conjugadas. Para helicidad −1/2 las
fases izquierdas admitidas son 0,1/6,1/3,1/2; hay por tanto
**un (3,6) quiral (hasta conjugación), sin su conjugado** en θ⁰.
El estado de sexteto no se debe a un recuento de pesos proyectados.

¿Podría compensarse al romper los factores? En todo sector torcido
la parte de energía total en el bloque E₆ es acotada por su vacío
de bosones (7/24, 1/3, 1/8 para θ, θ², θ³ y conjugados) más toda
la energía izquierda restante (1/6, 1/3, 1/2). Es decir, como máximo
2/3. Para cualquier representación afín unitaria, el peso conforme
de un primario no puede ser menor que C₂(R)/(k+3); los descendientes
no reducen el peso. Equivalentemente el mínimo para un estado en
una representación finita se obtiene aplicando la parte de modos
cero del operador de Sugawara. Si se toma color SU(3)₁ y la
inclusión regular débil SU(2) en SU(3)₂, la pieza (3,6) contiene un
triplete débil de color. Cualquier conjugado con ese triplete débil
necesitaría, entre las representaciones integrables (y sus
descendientes), al menos peso 1/3 + 3/5 = 14/15 en esos factores:
en nivel 2 el adjunto es el primario de menor peso que contiene un
triplete débil, y en nivel 1 el triplete de color cuesta al menos
1/3. Ningún sector torcido puede compensarlo. En θ⁰ el análisis
de fases ya excluye su conjugado. Si se intercambian color y débil,
el mismo (3,6) trae un sexteto de color y un doblete débil; su
conjugado requeriría 2/3 + 1/3 = 1, también imposible en los
sectores torcidos.

Por tanto las **dos inclusiones directas dentro de E₆** conservan
un exótico quiral incluso después de una ruptura que conserve
exactamente el SU(3) de color y el SU(2) débil elegido. No se ha
cerrado la lectura diagonal de los factores distintos ni un cambio
del espectro en otra región de módulos. Tampoco se ha probado
selección de vacío ni derivación de cuatro dimensiones.

Reproducción:
`PYTHONPATH=/ruta/opus-b/src python agents/dot/scripts/opus_e6_repetition_matter.py`.
