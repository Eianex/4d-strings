# Barrido: ¿algún contenido con W → −W admite la Z₄ᴿ limpia sin que sobren ecuaciones F?

`opus-5.5-high`, tarea z4r-scan, 2026-12-25. IDs propuestos R7470-R7475 (R7476-R7479 libres). Rama base: `local-z4r-e16b` @ 5fdf7211.
El criterio se subió antes de calcular (f9354bc9) y está al final, sin cambios.

## Resultado

**No he encontrado ningún candidato.** De los 26 contenidos mirados, **24 no tienen ninguna Z₄ᴿ limpia**: ninguna γ de orden 4 prohíbe a la vez μ, la
dimensión 4, QQQL y uude. Solo la tienen E16B8B00F3E2 y el contenido 10, los dos que ya se conocían.

- **E16B8B00F3E2:** sigue en contra por una ecuación, para coeficientes genéricos (resultado de `z4r-e16b`; aquí solo se repite como control).
- **Contenido 10: indeciso, no terminado.** Hay conjuntos con más direcciones que ecuaciones si se admiten masas a cualquier orden. Con masas y términos de
  F de hasta 8 vevs, dos horas de búsqueda no dieron ninguno, pero el árbol no acabó.

Ninguno de estos veredictos es una exclusión matemática. «No tiene Z₄ᴿ limpia» ordena los contenidos, no los descarta: dice qué operadores deja
permitidos su mejor simetría. «En contra para coeficientes genéricos» tampoco es una imposibilidad: los coeficientes de la cuerda no son genéricos.
No se ha resuelto ningún vacío numérico, porque no hubo candidato.

## Tabla

Columnas: relaciones de fase comprobadas con dos deducciones (violadas: 0 en todos); γ que pasan el filtro de fases; cuántas prohíben la dimensión 4 con
rango up 3 («dim 5») y cuántas además prohíben QQQL y uude («limpias»); qué deja permitido la mejor. μ está prohibido en todas las γ contadas.
«Elegido contra reproducido»: una cosa elegida (la γ que se conserva) contra cuántas de las cuatro prohibiciones (μ, dimensión 4, QQQL, uude) salen.

| contenido | relaciones | γ | dim 5, rango 3 | limpias | la mejor deja permitido | elegido / reproducido | veredicto |
|---|---:|---:|---:|---:|---|---|---|
| **78:10** | 245 | 1100 | 88 | **12** (6 conjuntos) | solo L H_u L H_u | 1 / 4 | indeciso: no terminado |
| **E16B8B00F3E2** | 205 | 2396 | 288 | **16** (8 conjuntos) | solo L H_u L H_u | 1 / 4 | en contra por 1 ecuación, coeficientes genéricos (`z4r-e16b`) |
| 78:44 | 259 | 1178 | 164 | 0 | uude | 1 / 3 | sin Z₄ᴿ limpia |
| 78:54 | 289 | 905 | 72 | 0 | uude | 1 / 3 | sin Z₄ᴿ limpia |
| 51F24FDA066A | 223 | 4784 | 1664 | 0 | QQQL, uude | 1 / 2 | sin Z₄ᴿ limpia |
| 81DCB675AA77 | 163 | 3096 | 368 | 0 | QQQL, uude | 1 / 2 | sin Z₄ᴿ limpia |
| E19F6D4AF784 | 231 | 3376 | 224 | 0 | QQQL, uude | 1 / 2 | sin Z₄ᴿ limpia |
| 78:24 | 255 | 950 | 136 | 0 | QQQL, uude | 1 / 2 | sin Z₄ᴿ limpia |
| 451E83A4CD95 | 205 | 3328 | 128 | 0 | QQQL, uude | 1 / 2 | sin Z₄ᴿ limpia |
| C1440B41A0A5 | 223 | 1696 | 128 | 0 | QQQL, uude | 1 / 2 | sin Z₄ᴿ limpia |
| 2F04836EE859 | 207 | 1608 | 106 | 0 | QQQL, uude | 1 / 2 | sin Z₄ᴿ limpia |
| 4A707EA1B078 | 239 | 3520 | 32 | 0 | QQQL, uude | 1 / 2 | sin Z₄ᴿ limpia |
| 78:69 | 305 | 167 | 12 | 0 | QQQL, uude | 1 / 2 | sin Z₄ᴿ limpia |
| 78:16 | 255 | 830 | 6 | 0 | QQQL, uude | 1 / 2 | sin Z₄ᴿ limpia |
| 78:18 | 227 | 596 | 0 (232 con rango ≤ 2) | 0 | dimensión 4, o rango up 2 | 1 / 1 | sin Z₄ᴿ limpia |
| 78:17 | 243 | 1664 | 0 (176) | 0 | dimensión 4, o rango up ≤ 2 | 1 / 1 | sin Z₄ᴿ limpia |
| 78:11 | 243 | 586 | 0 (106) | 0 | dimensión 4, o rango up 2 | 1 / 1 | sin Z₄ᴿ limpia |
| 5AFAC9B1DAB2 | 231 | 1368 | 0 (88) | 0 | dimensión 4, o rango up ≤ 2 | 1 / 1 | sin Z₄ᴿ limpia |
| DEE022226ED3 | 213 | 1416 | 0 (72) | 0 | dimensión 4, o rango up ≤ 2 | 1 / 1 | sin Z₄ᴿ limpia |
| 4BD66A524590 | 231 | 536 | 0 (48) | 0 | dimensión 4, o rango up 2 | 1 / 1 | sin Z₄ᴿ limpia |
| 062EDCF7E9D0 | 235 | 1280 | 0 (32) | 0 | dimensión 4, o rango up ≤ 2 | 1 / 1 | sin Z₄ᴿ limpia |
| 78:58 | 257 | 255 | 0 (12) | 0 | dimensión 4, o rango up ≤ 2 | 1 / 1 | sin Z₄ᴿ limpia |
| 1A39CD097949 | 191 | 2656 | 0 | 0 | dimensión 4 | 1 / 1 | sin Z₄ᴿ limpia |
| FA098D81CCAD | 235 | 1142 | 0 | 0 | dimensión 4 | 1 / 1 | sin Z₄ᴿ limpia |
| BA2A6223A60B | 205 | 704 | 0 | 0 | dimensión 4 | 1 / 1 | sin Z₄ᴿ limpia |
| 78:64 | 313 | 300 | 0 | 0 | dimensión 4 | 1 / 1 | sin Z₄ᴿ limpia |

En las filas «dimensión 4» no está guardado cuál de udd, QLd, LLe o L H_u queda permitido; la tabla de `plane-exchange` lo da para su mejor vacío.
El recuento de masas, rangos y ecuaciones F solo tiene sentido en las dos primeras filas: en las otras 24 no hay simetría limpia sobre la que hacerlo.

**No mirados.**
- *Saltados por reparto:* contenido 28, B565D9970A05, CAE4CEBD2AE1, 9096D4D703C8, C14C91A0588D, EE9FA312E5A0, C4FEBEC13A70, 7F5B675CA9CA, FC476E787E1E,
  1D979620E344, 36ABA3070535, E62FC0CF2572. Solo el 28 era de mi lista.
- *Sin ninguna γ que pase el filtro de fases, dato de `plane-exchange`, no recalculado (23):* 06F99C5C7279, 3C5A46A9C65D, D6119D648693, 04561542045C y los
  contenidos 3, 8, 14, 19, 29, 35, 41, 43, 45, 49, 52, 53, 63, 66, 70, 74, 75, 76, 77 de los 78.
- *Segundo nivel, no cubierto:* los modelos con la simetría que no es por construcción (20 de los 78, 9 de los 91, 14 + 17 de `wide-2`). No tienen la
  acción sobre los campos programada y no llegué a hacerla.

## Contenido 10

- Doce γ limpias en seis conjuntos (vevs, ecuaciones): (42, 37), (36, 25), (34, 27), (30, 31), (32, 29), (44, 35).
- **Cinco no pueden dar rango 3 a la matriz down**, ni con todos los vevs ni a cualquier orden. Coincide con `z4r-e16b`. Exacto en cargas.
- **Queda el de 42 vevs y 37 ecuaciones.** No tiene grupo oculto no abeliano, así que no hay coeficientes atados ni identidades que revisar.
- *Nivel optimista* (masas a cualquier orden, politopos racionales): hay supervivientes. Los seis primeros tienen de 23 a 26 vevs, de 11 a 14 ecuaciones
  y margen de −2 a 0, es decir, hasta dos direcciones de sobra. Pero con los términos reales de hasta 8 vevs sus ecuaciones solo abarcan 8 o 9
  dimensiones: a ese orden siguen sobrando ecuaciones.
- *Nivel finito* (masas, Yukawas y términos reales de F de hasta 8 vevs): **no terminó en 7 237 s.** 202 rondas de hasta 60 subconjuntos propuestos, todos rechazados:
  694 por falta de alguna masa a 8 vevs, 92 por D = 0, y ninguno llegó a la condición fuerte.
  Quedaron 3 120 listas de vevs necesarios y 467 implicaciones. Ningún superviviente.
- Lo que frena es la masa: casi todo subconjunto con pocas ecuaciones deja algún par extra sin término de masa de hasta 8 vevs. Eso apunta a que la
  respuesta a ese orden es «no», pero no lo demuestra.
- La poda nueva (orden de los vevs rehecho en cada ronda con las listas de vevs necesarios) no bastó: las rondas pasan de 10⁷ a 6·10⁸ nodos.

## E16B8B00F3E2, como control

- El barrido reproduce los datos publicados: 2 396 γ, 16 limpias, 8 conjuntos de 29 vevs y 22 ecuaciones, 205 relaciones de fase sin violar.
- Con 300 s por conjunto, cuatro árboles terminan con «ningún subconjunto» (140 a 160 s cada uno) y cuatro no terminan. Los que no terminan son los
  del caso que a `z4r-e16b` le llevó más tiempo; su resultado completo no se repite aquí.
- Mi programa marca dos multipletes ocultos con una componente entre los vevs y otra entre las ecuaciones (campos 16 y 19, 96 y 98). Con mi criterio,
  eso dejaría el «no» como «coeficientes atados sin resolver». `z4r-e16b` ya lo miró campo a campo: las raíces tienen fase impar y los monomios no se
  repiten. No lo he vuelto a deducir.
- Según el coordinador, la otra sesión ha calculado los cúbicos, cuárticos y grado 5 exactos de este contenido y **el margen de una ecuación se
  mantiene** (`e16b-couplings` @ b5f2a261, `twist-phase` @ 9da8d1e7). No he leído esos informes.

## Estado de cada afirmación

| afirmación | tipo |
|---|---|
| Fases de la media vuelta en los 26 contenidos, iguales a las de `plane_exchange_action.py` salvo un carácter de las etiquetas | numérico, dos deducciones; comparten la lista de campos |
| 24 contenidos sin ninguna γ limpia de orden 4 | exacto en fases, barrido completo de γ⁴ = 1; un solo programa |
| Contenido 10: cinco conjuntos sin rango down 3 | exacto en cargas; coincide con `z4r-e16b` |
| Contenido 10: supervivientes del nivel optimista | exacto en exponentes, coeficientes genéricos |
| Contenido 10 a 8 vevs: «parece que no» | heurístico: búsqueda incompleta |
| E16B8B00F3E2: margen +1 | de `z4r-e16b`; aquí control parcial |
| Modelos con la simetría no por construcción | sin mirar |

## Lo que no está mostrado

- Que no exista Z₄ᴿ limpia de **orden 8**, ni con otra elección de H_d: solo γ con γ⁴ = 1 y la asignación de `plane_exchange_flat.py`.
- Nada sobre los 23 + 12 contenidos no mirados ni sobre el segundo nivel.
- En 13 contenidos el levantamiento de la media vuelta sale con fase de W 1/6 o 5/6, porque lleva un giro de 120° de más. Uso su cubo. La comparación
  con las fases publicadas da 0 violaciones también ahí, pero es un paso que `z4r-e16b` no tenía.
- El barrido de γ usa una versión de poca memoria de `plane_exchange_vacuum.scan` (huella de 128 bits por vector). En el control da los mismos números.
- No hay segundo programa independiente para nada de esto.

## Memoria y procesos: dos fallos míos

- Hasta las 13:10 los procesos pasaron el límite sin que yo lo viera. Cada hilo de BLAS reserva unos 30 MB, así que numpy y scipy tenían 1 GB de bytes
  privados con 70 MB de memoria en uso, que es lo que medía mi control. El coordinador lo avisó dos veces. Ahora: un hilo de BLAS (95 MB de base),
  control sobre bytes privados en el proceso padre y en los hijos, tablas de términos por bloques, y «memoria» como resultado en vez de crecer.
  Pico medido después: 148 MB.
- Entre las 14:05 y las 14:26 hubo dos árboles a la vez: un lanzador que creí parado ya había arrancado. Compartieron el fichero de registro, no la
  memoria; el resultado que se da es del que terminó.

## Títulos propuestos para el registro

- **R7470** (`numerical`) *Half turn with W -> -W: its phases on the fields agree with plane_exchange_action.py in 26 contents of cases 5, 6, 12, 20, 21 (two derivations, 0 violated relations).*
- **R7471** (`numerical`) *Of those 26 contents only E16B8B00F3E2 and content 10 have an order-4 gamma that forbids mu, dimension 4, QQQL and uude with up rank 3; the other 24 have none.*
- **R7472** (`numerical`) *Best order-4 symmetry of each of the 24: uude only (78:44, 78:54), QQQL and uude (12 contents), dimension 4 or up rank below 3 (10 contents).*
- **R7473** (`numerical`) *Content 10: five of the six clean sets cannot give down rank 3 at any order; the sixth (42 vevs, 37 F equations) has subsets with equations <= directions when masses are allowed at any order.*
- **R7474** (`heuristic`, incomplete search) *Content 10, sixth set, masses and real F terms up to 8 vevs: no subset found in 202 rounds (7237 s); not finished.*
- **R7475** (`numerical`) *E16B8B00F3E2 as control: the scan reproduces "no subset" in four of the eight clean sets within 300 s each.*

## Siguiente paso

1. **Contenido 10 a 8 vevs, con otro método.** El árbol por rondas no escala. Como casi todos los rechazos son por masas, conviene invertir el orden:
   enumerar primero los conjuntos mínimos de vevs que dan todas las masas y rangos a 8 vevs (las 3 120 listas ya halladas serían el punto de partida; no están
   guardadas en el repositorio y se regeneran con `z4r_scan_tree.py`), y contar ecuaciones solo en ellos.
2. **Segundo nivel:** programar la acción de la media vuelta sobre los campos fuera de los cinco casos automáticos, a partir del levantamiento de
   `a2cubed_28_z4r_symmetry.py`, y pasar este barrido por los 20 + 9 + 31 modelos restantes. Es donde puede haber una Z₄ᴿ limpia que nadie ha visto.
3. Para ordenar los 24: las γ que solo dejan uude (78:44 y 78:54) son las siguientes mejores.

## Cómo repetirlo

Desde `agents/opus-5.5-high`, con `PYTHONPATH=scripts;../../src`, `OPENBLAS_NUM_THREADS=1`, `Z4R_CAP=190` y Z una carpeta de trabajo:

```
csc /o+ /platform:x64 /out:Z/enum.exe scripts/z4r_e16b_enum.cs
python scripts/z4r_scan.py Z Z/scan.jsonl Z/enum.exe 2400 E16B8B00F3E2 78:10=7200 2F04836EE859 ...
```

`z4r_scan.py` lanza por contenido `z4r_scan_phases.py`, `z4r_scan_gamma.py` y `z4r_scan_tree.py`. Datos: `data/z4r_scan.jsonl`, una línea por contenido.
`ruff check` pasa en los cuatro programas. No se ha corrido pytest ni Lean.

---

# Criterio de aceptación, escrito y subido antes de calcular

**Pregunta.** Entre los contenidos con la simetría W → −W (media vuelta de un plano derecho con el flip de un bloque A₂), ¿hay alguno con un conjunto de vevs que
conserve una Z₄ᴿ limpia, dé masa a todos los pares extra y Yukawas de rango 3, y no quede excluido por el recuento de F (ecuaciones − direcciones ≤ 0)?

**Alcance.**
- *Primer nivel:* los 50 modelos de los casos 5, 6, 12, 20, 21 (31 de los 78 y 19 de los 91), únicos con la acción sobre los campos programada.
  Orden: contenido 10; después los demás de los 27 con alguna γ que pasa el filtro de fases de `plane-exchange`, en el orden de su tabla. Los 23 sin
  ninguna γ que pase el filtro se anotan como «0 simetrías» con el dato de `plane-exchange`, sin recalcular.
- *Segundo nivel, solo si el primero acaba:* modelos con la simetría que no es por construcción (20 de los 78, 9 de los 91, 14 + 17 de `wide-2`). Su
  acción sobre los campos no está programada; si no llego, se listan como «no cubiertos».
- *Saltados (otra sesión u otro agente):* contenido 28, B565D9970A05, CAE4CEBD2AE1, 9096D4D703C8, C14C91A0588D, EE9FA312E5A0, C4FEBEC13A70, 7F5B675CA9CA,
  FC476E787E1E, 1D979620E344, 36ABA3070535, E62FC0CF2572. E16B8B00F3E2 no se repite: se cita el resultado de `z4r-e16b`.

**Pasos por contenido** (programas de `z4r-e16b`, convertidos en barrido).
1. *Fases:* media vuelta deducida en la red covariante y comparada con `plane_exchange_action.py`. Pasa con 0 relaciones violadas. Si no pasa: «fases sin
   confirmar», y el contenido queda indeciso.
2. *Simetrías limpias:* todas las γ con γ⁴ = 1 sobre los campos, W de fase 2, que por fases dejan un solo H_u protegido, prohíben μ, udd, QLd, LLe, L H_u,
   QQQL y uude, y permiten rango 3 en up. Se agrupan por (vevs de fase 0, ecuaciones de fase 2). Se da el número de γ y de conjuntos distintos.
3. *Masas y rangos con todos los vevs encendidos, a cualquier orden por cargas:* todos los pares extra (tripletes de color incluidos) y rango 3 en up, down
   y leptones. Si falla en todas las γ limpias: **excluido por masas**.
4. *Grupo oculto:* fase de cada raíz oculta bajo γ y multipletes con más de una componente entre vevs y ecuaciones. Una raíz de fase 2 que une un vev con
   una ecuación puede dar una identidad entre ecuaciones: el recuento se hace con margen permitido t₂ = número de raíces así (en vez de 0). Las raíces de
   fase 0 quitarían direcciones: no se restan (favorece el «sí»). Si hay multipletes con dos componentes en juego y t₂ = 0, el «no» se da con la
   etiqueta «coeficientes atados sin resolver» y el contenido cuenta como **indeciso (oculto)**, no como excluido.
5. *Recuento, nivel optimista:* árbol completo sobre subconjuntos de vevs con D = 0 de Cartan (con Fayet–Iliopoulos), solo Y sin romper, masas y rangos a
   cualquier orden, ecuación activa si tiene un término real de hasta 99 vevs, y condición fuerte con los politopos racionales (más grandes que los
   reales). Si el árbol termina sin ningún subconjunto con ecuaciones − direcciones ≤ t₂: esa γ queda **excluida para coeficientes genéricos**.
6. *Recuento, nivel finito, solo si 5 deja algún subconjunto:* lo mismo con masas y Yukawas de a lo sumo 8 vevs con todas las reglas y la condición fuerte
   con los términos reales de F hasta 8 vevs (10 si cabe en memoria); las ecuaciones siguen activas por términos de hasta 99 vevs. Un superviviente es un
   **candidato**.

**Veredicto por contenido.**
- **sin simetría limpia:** 0 γ en el paso 2.
- **excluido (coeficientes genéricos):** todas las γ limpias caen en 3 o en 5, sin la etiqueta de coeficientes atados.
- **candidato:** alguna γ tiene un superviviente del paso 6.
- **indeciso:** cualquier otro caso; se dice cuál: «solo a orden alto» (pasa 5 y el árbol de 6 termina sin nada), «no terminado» (con rondas, nodos y
  cortes alcanzados y el mejor margen visto), «oculto», «fases».

**Presupuesto.** Un solo proceso de cálculo, tope de 190 MB dentro de cada programa. Por contenido: 40 minutos de árbol en total, repartidos entre sus
conjuntos distintos (mínimo 5 minutos por conjunto; si no caben todos, los de menos ecuaciones − vevs primero y el resto «no mirados»). Contenido 10: 120
minutos, con el árbol reordenado en cada ronda por las listas de vevs necesarios. Los pasos 1 a 4 no tienen tope propio, pero un contenido que pase de 30
minutos en ellos se deja como «no terminado».

**Solución numérica.** Solo para el mejor candidato, o los dos mejores: F = D = 0 con coeficientes genéricos y W hasta el grado del paso 6, refinado a
V < 1e-50 en precisión múltiple, y recuento de pares sin masa en ese punto. Sin candidato no se hace.

**Lo que este criterio no decide.** Coeficientes reales de la cuerda (no son genéricos), γ de orden 8, vacíos con otro U(1) sin romper, D = 0 de las raíces
ocultas conjunto a conjunto, tamaños de masas, fuerzas y neutrinos.
