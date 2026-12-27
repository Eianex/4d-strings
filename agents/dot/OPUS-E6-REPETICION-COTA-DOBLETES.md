# Cota a los dobletes de color en la órbita de repetición E₆

Corte del 22 dic. 01:07 UTC: dot `e0e4fa9`, main `872cd62`,
dev `08cfba8`, math/main `37276c1`, Astra `8081543`, Opus-b
`3080cb0`, Opus-high `c305d62`. Revisados #130, #605, #606 y #798;
R6018 investiga leptones y la simetría R del **otro** representante.
Aquí seguimos la órbita de repetición de 216 planos y sus dos grupos
de corrientes (ocho cosetos).

## Corrección de la lectura de θ¹

**Corrección posterior al cálculo original de esta sesión:** no es
válida la cota global de dos dobletes que figuraba aquí. La rutina
rápida de cargas usaba la base de `z6ii_chirality.invariant_basis`,
mientras que las corrientes usaban la base de `Orbifold.I`. Ambas
son bases de la misma red fija, pero su matriz de cambio no es la
identidad. Se ha corregido el script: se convierten las cargas por la
matriz exacta (F_1GF_0^T(F_0GF_0^T)^{-1}) y se cotejan con el
espectro modular físico, normalizando también los tipos de claves
racionales.

- θ¹ tiene 27 cargas con tres componentes de Weyl cada una; **18
  pasos orientados** por raíces del par D₄, no cero. Sigue sin haber
  pasos por las seis raíces del D₄ fijo. θ⁵ es conjugado.
- θ²/θ⁴: en los cuatro casos SU(2)³ las tres parejas de raíces del
  par conectan una arista disjunta cada una, con tres estados
  de helicidad elegida en cada extremo. La cota de un doblete de
  color por sector y por SU(2) directo vale **solo** para estos dos
  sectores; no se puede extender al espectro completo.
- θ³: el censo en coordenadas ambiente no usa esas dos bases y se
  conserva. Las energías en los tres soportes (D₄ fijo, E₆ fijo,
  par D₄ intercambiado) son (1/6,0,1/3) con 48 momentos,
  (1/2,0,0), (0,1/2,0), (0,0,1/2) con 24 momentos cada uno y
  el origen con un momento. En la capa mixta las 24 raíces del
  D₄ fijo tienen producto cero. Ninguna raíz es anti-invariante
  por θ³; un sector de bloque con momento y excitación nulos
  no permite pasos de raíz. La lectura de θ³ no aporta una
  justificación para borrar las contribuciones de θ¹.

Hay que leer la Cartan completa para distinguir las representaciones,
no inferirlas de dos histogramas en bases incompatibles.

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
