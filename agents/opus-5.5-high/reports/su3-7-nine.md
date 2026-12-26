# SU(3)⁷: los nueve conjuntos con top de singlete

Tarea `su3-7-nine`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8020 a R8027 (solo propuestas). Sin PR.

## Criterios (fijados antes de calcular)

Leído antes: `RULES.md`, `su3-7-condensate.md`, `su3-7-vacuum.md`, los programas `su3_7_*` y #857. Nada ejecutado.

1. **Ecuaciones que cuentan.** Para cada conjunto S de `data/su3_7_top_singlets.txt`: las ecuaciones F permitidas por el retículo, menos las que la invariancia gauge de W hace redundantes
   (un generador roto con la misma carga discreta da una relación exacta entre ellas). Se compara con el número de direcciones D-planas de S.
2. **Tres respuestas.**
   * *Resuelto para cualquier coeficiente*: hay un punto con todos los campos de S distintos de cero, D = 0 y grupo del Modelo Estándar, donde las ecuaciones se cumplen por W₃ exacto, por ser cero el invariante o por la relación gauge, y todo lo que
     queda se puede absorber (jacobiano de rango completo en ese punto) sean cuales sean los coeficientes desconocidos. Se dice si vale a todo orden o hasta un grado.
   * *Resuelto solo para algunos*: hace falta que un coeficiente desconocido (o una razón) sea cero, distinto de cero o tenga un valor. Se dice cuál. «Distinto de cero» se da aparte de «con un valor preciso».
   * *Imposible*: las ecuaciones exactas fuerzan a cero un campo que hace falta para el grupo o para D = 0. Requiere argumento o certificado, no una búsqueda numérica fallida.
   Si nada de eso se consigue, «sin decidir», con lo que falta.
3. **Coeficientes de grado 4.** Primero el invariante con tensores en S. Si no es cero, se intenta el coeficiente solo si basta una cuenta con campos libres; si no, se dice que es desconocido.
4. **Hasta qué grado.** Primer término permitido, con invariante distinto de cero cuando se pueda construir (grado ≤ 6), que no se puede absorber.
5. **Supervivientes.** Parejas extra: rango de cada matriz con los invariantes construidos y su orden; top; μ; fuerzas a un lazo con esas masas (fallo ≤ 0,5 en 1/α, como siempre); protón. Los números que dependen de coeficientes desconocidos no cuentan como
   reproducidos. Si hace falta un ejemplo, un solo juego de coeficientes, dicho como tal; sin campañas de sorteos.
6. **Segundo código** para el grupo y D = 0 del mejor: tensores escritos aparte, ≥ 34 cifras, V < 10⁻⁵⁰.
7. Si no sobrevive ninguno, este modelo queda cerrado por ahora, con las hipótesis dichas. Es un orden de preferencia, no una sentencia. Cuatro horas, un proceso.
