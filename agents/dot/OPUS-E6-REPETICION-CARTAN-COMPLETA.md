# Cartan de rango 14: reconstrucción candidata y criba de inclusiones

Resultado complementario de la sesión 22 dic. 01:07 UTC, tras
corregir la matriz de cambio de base de θ¹ en la nota precedente.
Se usan los mismos cortes de ramas. Es una reconstrucción numérica
contrastada del modelo, no una prueba todavía de equivalencia de
todos los correladores de los dos VOA.

## Construcción y controles

1. En el bloque E₆ de soporte fijo se sustituye el giro exterior
   de orden seis por la involución de diagrama ω más el
   desplazamiento `2δ = (0, 2/3, 0, 4/3, 0, 0)`, en coordenadas
   de raíces simples. El recuento de autovalores en la adjunta
   es el mismo (16,9,18,8,18,9). Se conserva la red de Narain;
   H1 sigue pasando. La Cartan reticular sube de rango 6 a 10.
2. En los D₄ se eliminan los dos giros de Weyl de orden 3 mediante
   productos de dos reflexiones de raíces A₂, uno en el bloque
   fijo y otro en la monodromía de retorno del par. La diferencia
   entre elevaciones de retículo es una característica de signo:
   se comprueba su linealidad en los generadores y sus pares,
   se proyecta al subespacio fijo y se añade el desplazamiento
   toral correspondiente (ρ/3 y ρ/6 simetrizado sobre el par).
   La acción residual tiene cuatro pares de ángulo 1/2 a la
   izquierda, Cartan de rango **14**, desplazamiento fijo de orden
   divisor de seis.
3. En los ocho cosetos se contrastan **48 diccionarios completos**
   de (carga proyectada en la Cartan original, etiqueta de fermiones
   derecha) para los seis sectores, no solo el total. Coinciden
   todos. En la lectura refinada, los 38 vectores son 14 de Cartan
   y 24 raíces simples o sus combinaciones; sus cuatro o seis
   factores y niveles reproducen el tipo del OPE anterior. Todos
   los tensores cúbicos y mixtos gravitatorios de la Cartan de
   rango 14 se anulan; N=1 en los ocho cosetos.

La conjugación de los D₄ tiene el control de cociclo explícito.
Para el E₆ exterior se ha hecho la reconstrucción con ω y δ y
verificado el espectro y anomalías. No se afirma todavía una
conjugación explícita de todas las elevaciones y los correladores
en los módulos de pegado E₆. Es importante distinguir la
consistencia de esa reconstrucción de una identidad entre los
VOA. El control de trazas modulares y la comparación de las
acciones en todos los módulos siguen siendo pasos independientes.

## Criba de color y débil en la reconstrucción

Se descomponen exactamente los caracteres de peso de todo el
espectro de Weyl bajo cada inclusión de SU(3) × SU(2) de la forma siguiente:

- color en cualquier subconjunto no vacío de factores A₂,
  con cada proyección directa o conjugada;
- débil en cualquiera de los factores no usados por color,
  regular o principal si es A₂, directa si es A₁, y diagonales
  entre factores distintos;
- suma de etiquetas de Dynkin para las diagonales; la principal
  SU(2) de A₂ tiene coroot `2(H1 + H2)`.

No se asigna hipercarga. Se resta el carácter del conjugado,
mediante caracteres SU(3) de Gelfand–Tsetlin y cadenas SU(2).
La condición necesaria de índice es 3(3,2) + 6(3̄,1) y
ningún otro índice complejo bajo color×débil; se cuentan las
etiquetas de inclusiones, no grupos globales inequivalentes.

| Tipo de par D₄ | Cosetos | Inclusiones por coseto | Pasan por coseto |
|---|---:|---:|---:|
| SU(3)₂ | 4 | 464 | 15 |
| SU(2)₂³ | 4 | 758 | 0 |

Total 4.888 etiquetas. El error mínimo L1 de índice para los
cosetos SU(2)³ es nueve, con independencia de la elección
diagonal. Para el tipo SU(3)₂ hay 60 lecturas candidatas. Una
especialmente sencilla tiene color en el SU(3)₂ del par D₄ y
débil regular dentro del SU(3)₂ del E₆ fijo; ambos niveles iguales.
Esta lectura sí obtiene tres (3,2) de θ¹ en la reconstrucción,
y seis antitripletes netos. No son las dos fuerzas del E₆ fijo
que estaban obstruidas por el (3,6) de ese bloque. No se ha
calculado Y, ruptura supersimétrica ni las masas de los pares.

**Próximo paso:** cotejar la equivalencia física y asignar
hipercarga a la lectura (k_3=k_2=2), antes de formular una
conclusión fenomenológica. De momento no hay derivación de D=4.

Reproducción (el fichero es un pickle local propio generado por
el primer programa):
`PYTHONPATH=/ruta/opus-b/src python agents/dot/scripts/opus_e6_repetition_toral.py /tmp/e6-repeticion.pkl`
y
`python agents/dot/scripts/opus_e6_repetition_embeddings.py /tmp/e6-repeticion.pkl`.
