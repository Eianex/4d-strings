# W real bajo 0D0A9B9832EE y 0EF54B38C4FD: cúbicos y cuárticos exactos, ceros exactos, y los puntos rehechos

> **Nota de integración (26 de diciembre de 2026).** El punto de 0D0A9B9832EE de este informe usa 54 coeficientes sorteados que son cero exacto (R7973): ya está resuelto de nuevo en `m2-redo.md` (R8041 a R8048), y los números buenos son esos.

`opus-5.5-high` (Fable 5.2), tarea real-w, 2026-12-26. IDs R7776 a R7785 usados, solo propuestas (R7786 a R7789 libres). Base: `local-wide2-chosen` @ 6090f208 con `model/opus-5.5-high` @ 04e16d1d fusionado. Un solo código: nadie más lo ha comprobado. El criterio, subido antes de calcular (e6514460), está al final sin cambios; las desviaciones, en §7.

# Resultado

**Los siete puntos guardados siguen siendo ceros cuando se pone debajo el W de la cuerda hasta grado 5: ninguno muere. Todos llegan a un cero certificado con exactamente el grupo del Modelo Estándar; dos sin moverse apenas, cinco movidos. La puntuación casi no cambia: 0EF54B38C4FD 9 a 10 de 13, 0D0A9B9832EE 8 a 9 de 13. Ninguno reproduce todo.**

Lo que falla o sale distinto, primero:

1. **Los puntos viejos no son ceros del W real.** Evaluados con los coeficientes exactos dan V entre 1e-7 y 2e-2. Lo que sobrevive es el cero seguido por continuidad, no el punto.
2. **Los neutrinos fallan en los dos contenidos, ahora calculados en los dos.** 0D0A9B9832EE: los tres neutrinos quedan por debajo de 1e-5 eV en los 4 sorteos (hace falta 0,03 a 0,5 eV). 0EF54B38C4FD: sin masa, y en 2 de 6 sorteos un par de Dirac de 0,75 a 1,1 GeV.
3. **El μ de 0EF54B38C4FD es cero exacto a este orden** (1e-99 a 50 cifras), no «1e-6 GeV»: es un higgsino sin masa y μ pasa a ser un número elegido más.
4. **Más de la mitad del W de grado 6 a 8 de 0D0A9B9832EE es cero** por la regla de imágenes: 228 de 425 monomios. Los sorteos de la base los tenían todos encendidos.
5. **La búsqueda nueva con el W real encuentra muchos menos ceros** (1 a 4 soportes en 150 arranques por sorteo) y ninguno mejor que los seguidos.
6. **Ninguno de los dos puntos sigue a grado 9 en su soporte** (0 de 8 arranques), igual que en la base. El grado 9 está sorteado entero.
7. **El control 1 no se pudo hacer entrada a entrada** como estaba escrito (§7): la numeración de campos de la tabla publicada no es reproducible. Se hizo por multiconjuntos de módulos.

## Tabla

Mejor punto de cada contenido sobre el W real. Leyes de lo que sigue sorteado: A (la de la base) y B (módulo logarítmico uniforme entre 1/3 y 3). Las 13 comprobaciones están todas evaluadas.

| | 0EF54B38C4FD, carácter 16 | 0D0A9B9832EE, carácter 41 |
|---|---|---|
| **W real hasta grado** | **5** | **5** (no tiene términos de grado 5) |
| monomios de W: exactos / cero por regla / sorteados | 32 / 48 / 500 (de 580) | 34 / 228 / 197 (de 459) |
| cero certificado | V = 3e-122, cada ecuación < 1e-64 de sus términos | V = 2e-62, cada ecuación < 1e-34 |
| cómo llega desde el punto viejo | se mueve: distancia relativa 0,19, mismos 46 vevs | sobrevive: distancia 0,035, mismos 32 vevs |
| mayor vev; términos de F por grado 3…8 | 0,77; 0,25 / 0,058 / 3e-5 / 5e-4 / 5e-5 / 0,010 | 0,49; 0,018 / 0,019 / – / 0,0035 / 3e-6 / 0 |
| grupo gauge | exactamente el del Modelo Estándar | exactamente el del Modelo Estándar |
| **M reproducidas de 13**, ley A (4 sorteos) | 9, 10, 9, 10 | 8, 9, 9, 8 |
| **M**, ley B (4 sorteos; el cero se sigue otra vez) | 10, 10, 10, 9 | 9, 8, 8, 9 |
| fallan | protón por tripletes (6), rango up 1 (10), neutrinos (13); bottom/top en 2 de 4 (A) y 1 de 4 (B) | fuerzas (4, 5: error 7,5 a 8,2), rango up 2 (10), neutrinos (13); tau/bottom en 2 a 3 de 4 |
| (a) direcciones planas que eligen el punto | 40 | 20 |
| (b) **N elegidos** | 9 masas de pares + μ + 3 comunes = **13** | 3 masas de pares + μ ajustado + 3 comunes = **7** |
| (c) ligeros fuera de la puntuación | 20 de 59 singletes impares sin masa de Majorana; 19 estados neutros impares sin masa en total; generadores ocultos sin romper, sin contar | 11 de 43 singletes impares sin masa; 14 estados neutros impares sin masa; ídem |
| **línea** | **13 elegidos contra 9 a 10 reproducidas, W real hasta grado 5** | **7 elegidos contra 8 a 9 reproducidas, W real hasta grado 5** |

Nada se aparta: cada fallo es (E) en ese punto, no en el contenido. El orden de la clasificación no cambia (0EF54B38C4FD primero por M, 0D0A9B9832EE con menos números elegidos).

# 1. Coeficientes exactos (R7776, R7777, R7778)

`scripts/real_w.py` (construcción de campos como `e16b_couplings.fields`, para cualquier clave), con `higher_couplings_amplitude.Amplitude`, `twist_phase.Four` y `higher_couplings_run.Ward` sin tocar. Datos: `data/real_w_CLAVE.json` (controles, los λ y los C en la numeración de campos de esa ejecución).

| | E16B8B00F3E2 (control) | 0D0A9B9832EE | 0EF54B38C4FD |
|---|---|---|---|
| campos (con campo de giro) | 219 (94) | 218 (54) | 244 (84) |
| estados con oscilador izquierdo | 0 | 0 | 0 |
| cúbicos, no nulos | 206, 206 | 123, 123 | 135, 135 |
| cuárticos (0, 2, 4 campos de giro) | 523 (115, 362, 46) | 537 (234, 288, 15) | 347 (118, 225, 4) |
| cuárticos cero (0, 2, 4) | 0, 118, 38 | 0, 34, 3 | 0, 4, 2 |
| red covariante | rango 34, det −1 | rango 34, det −1 | rango 34, det −1 |
| dispersión entre imágenes y posiciones (0, 2, 4) | 8e-9, 2e-8, 3e-6 | 1e-8, 2e-8, 5e-7 | 8e-9, 2e-8, 5e-7 |
| cruce de canales, cuatro campos de giro | 2,9e-6 | 7,8e-7 | 7,8e-7 |
| generadores de raíz | 12 | 24 (16 ocultos, 4 de ellos con hipercarga) | 20 |
| identidad gauge, cúbicos (ecuaciones) | 1e-16 (404) | 1e-16 (356) | 1e-16 (352) |
| identidad gauge, cuárticos | 5e-16 (1034) | 8e-10 (1764) | 4e-16 (1170) |
| con un signo cambiado | 0,79 a 3,2 | 1,6 a 5,0 | 1,6 a 5,0 |
| cambiando cada cuártico no nulo de cuatro campos de giro | 1,77 | 1,77 a 2,5 | 2,5 |
| forma ±Λ·2^(n/6)·3^j, mayor distancia de n a un entero | 2e-6 | 5e-7 | 1e-7 |
| tamaño de los no nulos: mínimo, mediana, máximo | 0,56; 1,12; 2,82 | 1,00; 1,41; 2,51 | 0,89; 1,58; 2,51 |
| tiempo | 90 s | 28 s | 25 s |

- **Control 1 (valores publicados de E16B8B00F3E2, R7550).** Los 523 cuárticos y los 206 cúbicos tienen los mismos módulos que `data/e16b_couplings.json` como multiconjuntos (diferencia 0 a las 5 cifras guardadas), y los 219 campos tienen la misma firma de incidencias. Mismos recuentos de ecuaciones gauge (404, 202, 746, 86). **Los signos no se pueden comparar entrada a entrada:** la numeración de los campos cambia de una ejecución a otra y con ella el signo de convenio de cada campo; 21 de 523 valores con signo difieren como multiconjunto (6 de ellos son los de cuatro campos de giro, cuyo signo estaba sin fijar en la tabla publicada). Aquí la identidad gauge de los de cuatro campos de giro pasa (1e-16), como en `twist-phase`. *Numerical.*
- **Control 2:** pasa entero en los dos contenidos, con todos los generadores (color, débil y todo el grupo oculto, incluidas las raíces con hipercarga).
- **Control 3 (en las etiquetas de `wide2-chosen`).** `scripts/real_w_map.py build` y `check`. 140 de 143 componentes (156 de 159 en 0EF54B38C4FD) corresponden a un campo de la amplitud; las fases dentro de cada multiplete oculto salen de igualar los operadores de subida, sin ninguna contradicción en caminos cerrados (0,0). Los valores exactos caen en el espacio de los invariantes ocultos de `e62f_set_rules.py`: residuo relativo 4e-10 (0D0A9B9832EE: 20 productos de W, 52 de masas, 2 de Yukawas) y 5e-16 (0EF54B38C4FD: 17, 8, 5). Ningún producto con residuo por encima de 1e-6.
- **Tres singletes que son combinaciones.** En cada contenido seis campos de la amplitud comparten todas las cargas: son los pesos cero del octete de color y del triplete débil más tres singletes. Los tres singletes (60, 61, 62 en 0D0A9B9832EE; 75, 76, 77 en 0EF54B38C4FD) son las combinaciones que los generadores de color y débil anulan. Tienen etiquetas idénticas, así que la base dentro de ese espacio de dimensión 3 es un convenio.
- **Control 4 (reglas de ceros contra los cuárticos exactos del contenido):** ningún cero falso. La regla de sumas de niveles acierta los 3 y los 2 ceros de cuatro campos de giro; la de imágenes no ve ninguno de los 34 y 4 ceros de dos campos de giro (es cota inferior).
- **Grado 5.** 0D0A9B9832EE, carácter 41: no hay ningún monomio de grado 5. 0EF54B38C4FD, carácter 16: los 6 calculados (`scripts/real_w_five.py`, `data/real_w_0EF54B38C4FD_five16.json`): cuatro sin campos de giro, forma cerrada en dos ordenaciones, μ = 2,4981948 = Λ²/2 (dispersión 8e-11); dos con dos campos de giro, Monte Carlo, 3,969 ± 0,008, iguales entre sí como pide la raíz oculta que los une. Ninguno es cero.

# 2. Hasta qué grado es real W (R7779)

Coeficientes efectivos con un g común fuera: cúbico C, cuártico 1,12·λ, quinto 1,12²·μ, entre los factoriales de los campos repetidos.

| grado | 0D0A9B9832EE, carácter 41 (49 campos) | 0EF54B38C4FD, carácter 16 (54 campos) |
|---|---|---|
| 3 | 6 exactos | 10 exactos |
| 4 | 28 exactos (3 de ellos cero) | 16 exactos |
| 5 | no hay | 6: 4 exactos, 2 Monte Carlo (0,2 %) |
| 6 | 74: 48 cero por regla, 26 sorteados | 49: 7 cero, 42 sorteados (6 con cuatro campos de giro) |
| 7 | 252: 168 cero, 84 sorteados | 123: 10 cero, 113 sorteados (46 con cuatro) |
| 8 | 99: 12 cero, 87 sorteados (20 con cuatro) | 376: 31 cero, 345 sorteados |
| **real hasta** | **grado 5; 197 sorteados por encima** | **grado 5; 500 sorteados por encima** |

- Los ceros de grado 6 a 8 son casi todos de la regla de imágenes sin campos de giro (0D0A9B9832EE: 80 de 161 sin campos de giro y con un solo campo por pata, y 148 de 160 sin campos de giro con un singlete-combinación; 0 de 84 con dos campos de giro y 0 de 20 con cuatro). En 0EF54B38C4FD: 20 sin campos de giro, 16 con combinación, 6 con dos y 6 con cuatro (sumas de niveles).
- Un monomio con un singlete-combinación se da por cero solo si lo son todos sus monomios de campos de la amplitud.
- **Estado de la regla por encima de grado 5:** su validez (independencia del reparto de imágenes a N puntos) es *heuristic*; comprobada con integración a grado 4 (aquí y en R7554) y a grado 5 en el contenido 28 (R7624). Por eso se da abajo la sensibilidad sin ella.
- **Qué costaría el grado 6:** los 26 monomios de 0D0A9B9832EE son 8 + 2 sin campos de giro y 16 con dos. Con el Monte Carlo de `exact-higher` (8 millones de puntos, dos semillas, alrededor de un minuto por monomio de la amplitud, y los de combinación son de 3 a 9 cada uno) es alrededor de una hora, y allí una de cada tres integrales con dos campos de giro no convergía. En 0EF54B38C4FD 6 de los 42 llevan cuatro campos de giro: sin método. No se hizo.

# 3. ¿Sobreviven los ceros? (R7780, R7781)

`scripts/real_w_point.py carry`: homotopía de los coeficientes del sorteo a los reales en 10 pasos, mismo sorteo para lo que sigue sorteado, soporte libre; certificado a 90 cifras. Datos: `data/real_w_CLAVE_carry.jsonl`.

| contenido, punto viejo (sorteo) | V del punto viejo con el W real | camino | cero nuevo: V; mayor F relativa | distancia relativa | vevs | veredicto |
|---|---|---|---|---|---|---|
| 0D0A, 6,0 (3) | 1,7e-7 | completo | 3e-126; 6e-67 | 1,26 | 32 → 24 | se mueve (apaga 8) |
| 0D0A, 5,0 (2) | 5,8e-3 | completo | 5e-62; 4e-35 | 0,20 | 32 → 32 | se mueve |
| 0D0A, 7,0 (4) | 3,0e-5 | completo | 3e-63; 2e-35 | 0,089 | 31 → 31 | **sobrevive** |
| 0D0A, 7,1 (4) | 3,6e-5 | completo | 2e-62; 8e-35 | 0,035 | 32 → 32 | **sobrevive** (el de la tabla) |
| 0D0A, 4,0 (1), el que quedó sin decidir | 4,6e-9 | completo | 1e-62; 7e-36 | 1,70 | 34 → 32 | se mueve; mayor vev 1,12, serie dudosa (grado 8 en 0,19 del dominante) |
| 0EF5, paso 1, 2,0 (3) | 8,8e-5 | completo | 1e-124; 2e-66 | 0,19 | 46 → 46 | se mueve (el de la tabla) |
| 0EF5, 3,0 (2) | 2,3e-2 | completo | 3e-122; 7e-65 | 0,10 | 47 → 47 | se mueve (por 3e-4 del umbral) |

- Los siete tienen exactamente el grupo del Modelo Estándar (ningún vector con carga sin romper, ningún U(1) de más sobre campos con carga; raíces ocultas con hipercarga con multipletes enteros).
- En 0D0A9B9832EE la convergencia sigue siendo lineal (un valor singular casi nulo) y hace falta el Newton entero en mpmath; los ceros quedan en V de 1e-62, por debajo de 1e-50 y con cada ecuación en 1e-34 a 1e-36 de sus términos.
- 0EF54B38C4FD con los 6 de grado 5 puestos: los dos puntos se refinan sin moverse (V 3e-122 y 3e-125; términos de grado 5 en F: 3e-5 y 1e-3 del total).
- **Ley B** (cambia también la parte sorteada de W, así que el cero se sigue otra vez): 0D0A 7,1 sobrevive (0,032, 32 vevs, V 1e-59); 0EF5 2,0 se mueve (0,225, 46 vevs, V 4e-123).
- **Sin la regla de ceros** (los 228 monomios otra vez sorteados), 0D0A 7,1: cero certificado, grupo correcto, distancia 0,035, pero apaga 3 vevs (32 → 29). La existencia del cero no depende de la regla; el soporte sí.
- **Búsqueda nueva con el W real** (`data/real_w_CLAVE_search.jsonl`, sorteos 11 y 12, 150 arranques cada uno): 0D0A 1 y 2 soportes, los tres con el grupo correcto y certificados, con 21 a 25 vevs, mayor vev 0,85 a 1,8 y peor materia (uno tiene rango up 3 pero ninguna Yukawa down ni de leptones); 0EF5 4 y 4 soportes, 2 y 0 con el grupo correcto, los dos con la misma materia que el punto de la tabla. La base encontraba 8 a 14 soportes por sorteo con la misma receta.
- **Grado 9** (`data/real_w_cont.jsonl`, 54 y 437 monomios más, todos sorteados, sin mirar con la regla): V del punto con ellos 7e-9 y 1e-6; 0 de 8 arranques llegan a un cero en el soporte. No encontrado, no «no existe».

# 4. Puntuación (R7782, R7783, R7784)

`real_w_point.py checks` (las 13 de la base, sin cambios), `blocks` (masas de los pares con 50 cifras) y `neutrinos` (50 cifras). Entradas de masa y Yukawa de grado total 3 y 4: exactas. Datos: `data/real_w_checks_A.jsonl`, `_B.jsonl`, `real_w_blocks.jsonl`, `real_w_neutrinos.jsonl`.

| n.º | cosa medida | 0EF54B38C4FD, 16 | 0D0A9B9832EE, 41 |
|---|---|---|---|
| 1, 2 | grupo, familias, cargas | sí | sí |
| 3 | Higgs ligero | sí por el umbral; **μ = 0 a 50 cifras**: hay que ponerlo a mano | con μ ajustado: 2e13 a 4e14 GeV |
| 4, 5 | fuerzas | sí, error 0,0 con 9 masas libres (casi automático) | no: 7,5 a 8,2 (A), 7,5 a 7,7 (B) |
| 6 | protón, dimensión 5 | no: tripletes a pedir m_S de 5e15 a 1e16 GeV (A), 8e14 a 1e15 (B); directo pide 1e8 a 6e9 | sí: QQQL directo pide m_S de 3e10; ningún acoplo de tripletes |
| 7 | protón, dimensión 6 | sí | sí |
| 8 | extras fuera de alcance | con 9 masas elegidas | con 3 |
| 9 | top | sí: 0,97 a 1,19 del cúbico exacto | sí: 1,000 (el top es el cúbico exacto) |
| 10 | tres up con masa | no: rango 1 (segundo valor 1e-17) | no: rango 2 (charm/top 0,004 a 0,18; tercero 1e-19) |
| 11 | bottom/top | 2 de 4 (A: 0,06 a 0,84), 3 de 4 (B: 0,014 a 0,10) | 4 de 4 (A: 0,0015 a 0,0056), 3 de 4 (B) |
| 12 | tau/bottom | sí: 1,1 a 1,3 | 2 de 4 (A: 9e-4 a 0,16), 3 de 4 (B) |
| 13 | neutrinos | no: sin masa (1e-25 eV), y un par de Dirac de 0,75 a 1,1 GeV en 2 de 6 sorteos | no: los tres por debajo de 1e-5 eV |

**Masas de los pares con 50 cifras** (valores singulares en unidades de M_s = 1,36e18 GeV; «sin masa» = por debajo de 1e-30 del mayor del bloque). Coinciden con la cuenta en doble precisión; ningún par cambia de lado.
- 0D0A9B9832EE: sin masa un par u, un par d y un par e (0 o 1e-99). Con masa: L 0,107 y 0,03 a 0,04; Q 0,153; d 0,39, 0,15 y 2e-5 a 7e-5; e 0,27, 0,21, 3e-4, 0,24, 0,21; triplete débil 0,006 a 0,007; octete 0,010 a 0,017; bloque de Higgs 9e-5 a 1,6e-4 (ese es el μ que hay que ajustar).
- 0EF54B38C4FD: sin masa un par Q, un par d de cada paridad, tres pares e, el octete (0 exacto) y los dos tripletes débiles (2e-44, es decir 3e-26 GeV). Con masa: Q 3e-6 a 1e-5; d 0,002 a 0,004 y 2e-6 a 3e-6; el par de Higgs pesado 5e-8 a 1,4e-6; el ligero 1e-99.

**Neutros impares con 50 cifras.** 0D0A9B9832EE: 5 dobletes L, 2 dobletes H compañeros, 43 singletes impares; 11 singletes sin masa de Majorana (0 exacto) en los 4 sorteos y 14 estados sin masa en la matriz entera; los estados ligeros con peso en L pesan de 5e-15 a 2e-5 eV. 0EF54B38C4FD: 3, 0, 59; 20 singletes sin masa de Majorana (1e-40 del mayor) y 19 estados sin masa, en los 6 sorteos de las dos leyes.

**Los números elegidos, con la lista.** 0EF54B38C4FD: un par Q, dos pares d, tres pares e, dos tripletes débiles, el octete (9), μ (1), acoplo de la cuerda, m_S y ajuste electrodébil (3). 0D0A9B9832EE: un par u, un par d, un par e (3), μ ajustado (1), los 3 comunes.

# 5. Qué frases de `local-wide2-chosen` cambian

| frase de la base | ahora |
|---|---|
| «Ningún coeficiente exacto usado»; «con los cúbicos exactos los ceros se moverán» | W real hasta grado 5 en los dos caracteres. Se mueven entre 3 % y 170 %; ninguno se pierde |
| 0D0A9B9832EE: «cuatro de cinco candidatos son ceros de verdad» (R7737) | lo eran del W sorteado. Con el W real los cuatro no lo son (V 1e-7 a 6e-3); los cinco, incluido el que quedó sin decidir, llegan a ceros certificados del W real |
| 0D0A9B9832EE: 7 a 8 de 13, 3 + μ + 3, 20 planas; fallan fuerzas, rango up, bottom/top; neutrinos sin calcular | 8 a 9 de 13 con las 13 evaluadas, 3 + μ + 3, 20 planas; fallan fuerzas, rango up y neutrinos; bottom/top pasa (0,0015 a 0,0056 frente a 8e-5 a 6e-4) |
| 0EF54B38C4FD: «10 de 13 en los 4 sorteos» (R7735) | 9 a 10: bottom/top deja de pasar en todos (0,06 a 0,84 con la ley A; antes 0,001 a 0,05) |
| 0EF54B38C4FD: «μ sale 3e-7 a 2e-6 GeV» | μ es cero a este orden (1e-99 a 50 cifras); el número de doble precisión era ruido |
| 0EF54B38C4FD: «9 + 3 elegidos; 13 si se cuenta subir μ» | 13: μ hay que ponerlo |
| 0EF54B38C4FD: neutrinos de Dirac de 1 a 240 GeV en 3 de 4 sorteos (R7736) | 20 de 59 singletes sin masa se mantiene; el par de Dirac aparece en 2 de 6 sorteos y pesa 0,75 a 1,1 GeV; en los demás, sin masa |
| 0EF54B38C4FD: tripletes de 2e12 a 1e13 GeV, pedirían m_S de 1e15 | m_S de 8e14 a 1e16 según la ley; sigue fallando |
| «Reglas de selección por encima del orden cúbico: no comprobadas contra coeficientes exactos» | a grado 4 las reglas de las etiquetas dejan pasar 3 monomios de W (de 28) que son cero exacto en 0D0A9B9832EE y ninguno en 0EF54B38C4FD; de grado 6 a 8 dejan pasar 228 de 425 y 48 de 548 que la regla de imágenes anula |
| búsqueda: decenas de ceros por contenido | con el W real, 1 a 4 soportes por sorteo |
| «no continúa a grado 9» | igual |

No cambian: que la mayoría de los ceros de 0EF54B38C4FD tiene el grupo equivocado (aquí 2 de 8), las direcciones planas (40 y 20), la lista de masas elegidas, el rango de la Yukawa up.

# 6. Estado de cada afirmación

| afirmación | estado | evidencia |
|---|---|---|
| cúbicos y cuárticos de los dos contenidos | numerical (dispersión 2e-8; 5e-7 con cuatro campos de giro), identidad gauge 1e-9 o mejor | `real_w.py controls` |
| signo de los cuárticos con cuatro campos de giro | numerical, sobre la forma de `twist-phase` (R7620); un signo cambiado rompe la identidad | ídem |
| E16B8B00F3E2 reproducido | numerical en módulos (multiconjunto); signos entrada a entrada **no comprobados** | `real_w_map.py published`, §7 |
| paso a las etiquetas | numerical: invariancia oculta 4e-10 con matrices que no son las de la amplitud | `real_w_map.py check` |
| entradas de materia con carga exactas (patrón de componentes) | numerical para la invariancia oculta; el convenio de fases entre componentes de color y débil es un argumento escrito, **sin control independiente** | `real_w_map.py`, docstring |
| grado 5 de 0EF54B38C4FD | 4 exactos (8e-11), 2 numerical (0,2 %) | `real_w_five.py` |
| ceros por regla a grado 6 a 8 | heuristic en la validez, numerical en la aplicación; 0 falsos a grado 4 | `real_w_map.py zeros` |
| ceros de F = D = 0 del W real | numerical, 90 cifras, V < 1e-59 | `real_w_point.py carry` |
| masas de pares y neutros sin masa | numerical, 50 cifras | `blocks`, `neutrinos` |
| fuerzas y protón | heuristic (un lazo, rejilla de `a2cubed_28_joint.Forces`, sin umbrales de cuerda; protón como cota superior) | `wide2_chosen_checks.py` |
| «los puntos sobreviven» | numerical, para W real hasta grado 5 y sorteado por encima (dos leyes, un sorteo cada una) | – |
| segundo código | ninguno | – |

# 7. Desviaciones del criterio

- **Control 1.** El criterio pedía diferencia < 1e-6 entrada a entrada con la tabla publicada. No es posible: el orden de los campos que da el motor cambia de una ejecución a otra y la tabla publicada no guarda las etiquetas de sus campos. Hecho en su lugar: multiconjunto de módulos (iguales), firmas de incidencia de los 219 campos (iguales), recuentos de ecuaciones gauge (iguales). Es más débil que lo escrito. El trabajo no se paró porque la identidad gauge, que sí ve signos, pasa en los tres contenidos.
- **Búsqueda nueva:** 2 sorteos de 150 arranques, como estaba escrito; el tope de tiempo no cortó ninguno.
- **Ley B:** un solo punto por contenido, y un solo sorteo de W con cada ley.
- **«Sobrevive» con 0,10032:** el segundo punto de 0EF54B38C4FD queda como «se mueve» por 3e-4 del umbral; no moví el umbral.
- **Neutrinos con la ley B:** solo en 0EF54B38C4FD (2 sorteos).
- **Edición de un programa en marcha:** `real_w_map.py` se amplió (grado 5) mientras corría la cadena de seguimientos; los procesos posteriores cargaron la versión nueva, compatible. Los resultados de §3 con y sin grado 5 son ejecuciones distintas y se dicen aparte.
- Un fallo propio corregido antes de cualquier resultado: la primera cadena de seguimientos cayó entera por un error de programación y se repitió.

# 8. Lo que no está mostrado

- Nada con un segundo código.
- Los signos del control publicado entrada a entrada.
- El grado 6 y siguientes: 197 y 500 monomios siguen sorteados, y el grado 9 entero. Los ceros dependen de ellos: sin la regla de ceros el soporte de 0D0A cambia, y a grado 9 ninguno de los dos puntos sigue.
- Que la regla de imágenes valga a grado 6 a 8 (no hay integral que la compruebe ahí en estos contenidos).
- Entradas de materia de grado total 5 o más: sorteadas. Los cocientes bottom/top y tau/bottom dependen de ellas y se mueven un factor 10 entre sorteos.
- Operadores del protón con cuatro campos con carga (QQQL, uude): su coeficiente sigue sorteado; solo son exactos los de dos y tres patas con carga.
- Que no haya puntos mejores: la búsqueda nueva es de 300 arranques por contenido, en un carácter de cada uno.
- Los demás caracteres (64 y 84) y el punto de materia del carácter 36 de 0EF54B38C4FD.
- Kähler fuera del punto racional; umbrales de cuerda; las direcciones planas son el rango del jacobiano, no un recuento de módulos.
- Los generadores ocultos sin romper en cada punto: sin contar.

# 9. Cómo comprobar esto desde fuera

Desde `agents/opus-5.5-high`, con `PYTHONPATH=../../src;scripts`, `ALLORDERS_NOTOP=1` y W una carpeta de trabajo (C = clave, N = carácter):

    python scripts/real_w.py fields C W/C.f.pkl ; python scripts/real_w.py quartic W/C.f.pkl W/C.raw.pkl ; python scripts/real_w.py controls W/C.f.pkl W/C.raw.pkl OUT.json
    python scripts/allorders_labels.py C W/C.pkl ; python scripts/e62f_set_rules.py W/C.pkl N W/C.tN.pkl 8 7 8
    python scripts/real_w_map.py build W/C.pkl W/C.f.pkl W/C.raw.pkl W/C.map.pkl
    python scripts/real_w_map.py zeros W/C.pkl W/C.tN.pkl N 8 W/C.map.pkl W/C.f.pkl ZEROS.json 1500 ; python scripts/real_w_map.py check W/C.pkl W/C.tN.pkl N 8 W/C.map.pkl ZEROS.json
    python scripts/real_w_point.py carry W/C.map.pkl ZEROS.json A W/C.pkl W/C.tN.pkl N data/wide2_chosen_C_mp.jsonl 4,0 OUT.jsonl
    python scripts/real_w_point.py checks|blocks|neutrinos W/C.map.pkl ZEROS.json A W/C.pkl W/C.tN.pkl N OUT.jsonl 0,0 4 SCORE.jsonl

Para 0EF54B38C4FD, además `REAL_W_FIVE=data/real_w_0EF54B38C4FD_five16.json`. La numeración de campos de `data/real_w_C.json` es la de la ejecución que lo escribió: para usar los valores hay que rehacer `fields` y `quartic` (un minuto) o comparar por multiconjuntos.

Las tres pruebas más útiles para un segundo código:
1. La identidad gauge de los 537 cuárticos de 0D0A9B9832EE con sus 24 generadores (aquí 8e-10); y con el signo de uno cambiado (aquí ≥ 1,6).
2. Evaluar F y D en el punto de `data/real_w_0D0A9B9832EE_carry.jsonl`, línea 3, con solo los términos de grado 3 y 4 (exactos): los términos de grado 6 y 7 suman 0,0035 y 3e-6 frente a 0,018 y 0,019, así que el residuo debe ser del orden de 0,0035.
3. Un control que tiene que fallar: el punto viejo (`wide2_chosen_0D0A9B9832EE_mp.jsonl`, línea 4) con el W real debe dar V de orden 4e-5, no 1e-60.

No se ha ejecutado pytest ni Lean. `ruff check` pasa en los cuatro programas nuevos. Memoria máxima 141 MB.

# 10. Títulos propuestos para el registro (solo propuestas)

- R7776 (numerical): *0D0A9B9832EE: all 123 cubic and 537 quartic superpotential coefficients at the rational point; gauge identity with all 24 root generators to 8e-10; 37 quartics vanish; non-zero ones are ±Λ·2^(n/6), sizes 1.00 to 2.51.*
- R7777 (numerical): *0EF54B38C4FD: all 135 cubic and 347 quartic coefficients; gauge identity with all 20 root generators to 4e-16; 6 quartics vanish; the 6 degree-5 monomials of character 16 are Λ²/2 (four, closed form) and 3.969 ± 0.008 (two).*
- R7778 (numerical): *The exact coefficients of both contents, moved to the labels of e62f_set_rules.py, lie in the span of its hidden invariants to 4e-10; three neutral singlets of each content are combinations of the six fields that share the charges of the zero weights of the colour octet and the weak triplet.*
- R7779 (numerical; heuristic for the validity of the rule above degree 5): *Character 41 of 0D0A9B9832EE: W exact to degree 5 (34 monomials, no degree 5), 228 of the 425 monomials of degree 6 to 8 vanish by the picture rule, 197 stay drawn. Character 16 of 0EF54B38C4FD: 32 known to degree 5, 48 of 548 vanish, 500 stay drawn.*
- R7780 (numerical): *The stored zeros of 0D0A9B9832EE (character 41) are not zeros of the real W (V 1e-7 to 6e-3), but all five continue to certified zeros with exactly the Standard Model group: two within 0.035 and 0.089 on the same support, three displaced by 0.20 to 1.7.*
- R7781 (numerical): *The two stored zeros of 0EF54B38C4FD (character 16) continue to certified zeros of the real W to degree 5 on the same supports (displacement 0.10 and 0.19), with exactly the Standard Model group.*
- R7782 (numerical, heuristic for forces and proton): *Best point of 0D0A9B9832EE on the real W: 8 to 9 of the 13 checks with 7 chosen numbers and 20 flat directions; fails forces, up rank 2 and neutrinos (all three below 1e-5 eV).*
- R7783 (numerical, heuristic for forces and proton): *Best point of 0EF54B38C4FD on the real W: 9 to 10 of 13 with 13 chosen numbers and 40 flat directions; fails triplet exchange, up rank 1 and neutrinos; mu vanishes at this order with 50 digits.*
- R7784 (numerical): *At those points 11 of 43 and 20 of 59 parity-odd singlets have no Majorana mass with 50 digits, and the pair masses counted with 50 digits agree with the double-precision count.*
- R7785 (numerical): *With the real W a search of 150 starts finds 1 to 4 supports per draw, none better than the continued points; neither point continues to degree 9 on its support; without the rule zeros the point of 0D0A9B9832EE is still a zero but loses 3 vevs.*

# 11. Siguiente paso exacto

1. Calcular los 26 monomios de grado 6 de 0D0A9B9832EE, carácter 41, que la regla no anula (10 sin campos de giro y 16 con dos, lista en `data/real_w_0D0A9B9832EE_zeros41.json` por exclusión), con `exact_higher_masters.py six`, y de paso integrar 5 de los 48 que la regla da por cero: es la primera comprobación de la regla a grado 6 en este contenido. Con eso W es real hasta grado 6 y quedan 171 sorteados.
2. Con ese W, seguir el punto 7,1 y repetir la continuación a grado 9.
3. El rango de la Yukawa up es el fallo común: mirar, con las entradas exactas de grado 3 y 4, qué entradas de la matriz up están encendidas en cada punto (cuenta de reglas, sin búsqueda).

# Archivos

`scripts/real_w.py` (coeficientes y controles), `real_w_map.py` (paso a las etiquetas, reglas de ceros, control 3, `Exact`, W real), `real_w_five.py` (grado 5), `real_w_point.py` (seguimiento, y los programas de la base con el W real). `data/real_w_CLAVE.json`, `real_w_CLAVE_zerosN.json`, `real_w_0EF54B38C4FD_five16.json`, `real_w_CLAVE_carry.jsonl`, `_carryB.jsonl`, `real_w_0D0A9B9832EE_carry_norule.jsonl`, `real_w_0EF54B38C4FD_points5.jsonl`, `real_w_CLAVE_search.jsonl`, `real_w_checks_A.jsonl`, `_B.jsonl`, `real_w_blocks.jsonl`, `real_w_neutrinos.jsonl`, `real_w_cont.jsonl`.

# Criterio, escrito y subido antes de calcular

## Pregunta

Los puntos de `local-wide2-chosen` son ceros de un W cuyos coeficientes están todos sorteados. ¿Siguen siendo ceros, se mueven o mueren cuando los coeficientes cúbicos y cuárticos son los de la cuerda y se quitan los monomios que las reglas exactas anulan? ¿Cuántas de las 13 comprobaciones reproduce entonces el mejor punto de cada contenido, con cuántos números elegidos?

Orden: 0D0A9B9832EE (carácter 41) entero primero; después 0EF54B38C4FD (carácter 16).

## Qué se calcula y con qué

- **Coeficientes.** W = g Σ C φ³ + g² √α′ Σ λ φ⁴ + …, campos canónicos en el punto racional, como en `higher-couplings` (R7230-R7234). Programas ya existentes, sin tocarlos: `higher_couplings_amplitude.Amplitude` (cúbicos; cuárticos con 0 y 2 campos de giro), `twist_phase.Four` con la forma `twist_phase.Form` (cuatro campos de giro, signo fijado por el polo del vector sin masa, R7620), `higher_couplings_run.Ward` (identidad gauge), `e16b_couplings_zeros.Closure` (regla de imágenes, 0 y 2 campos de giro) y `twist_phase_zeros.Levels` (sumas de niveles, 4 campos de giro).
- **Todos** los cúbicos y cuárticos permitidos del contenido (con campos con carga también: hacen falta para la identidad gauge y para las masas y Yukawas), no solo los del carácter.
- **Paso a las etiquetas de `wide2-chosen`.** Los campos de la amplitud se identifican con las componentes (multiplete, componente) de `allorders_labels.py` por sector y cargas. Las fases relativas dentro de cada multiplete oculto se fijan igualando los operadores de subida de las dos descripciones; queda una fase por multiplete, que no cambia ninguna cantidad física. En las etiquetas, el coeficiente de cada producto de multipletes es un vector sobre sus invariantes ocultos: se resuelve por mínimos cuadrados a partir de los valores exactos de todos sus monomios de componentes.
- **Campos con carga.** Las etiquetas llevan solo el peso más alto del Modelo Estándar. El coeficiente de una entrada de masa o de Yukawa es el del monomio de componentes de un patrón fijo por tipo de entrada (el mismo para toda la matriz), con las fases de las componentes fijadas por los generadores de la propia amplitud. Si esto no cierra para algún tipo de entrada, esa entrada sigue sorteada y se dice.
- **Ceros exactos a grado ≥ 5.** La regla de imágenes y la de sumas de niveles sobre todos los monomios de W del carácter hasta grado 8 (tope de 60 s por monomio; los no mirados se cuentan). Un monomio cero anula la combinación de invariantes que lo contiene. Seis o más campos de giro, y estados con oscilador izquierdo: sin método; siguen sorteados y se cuentan.
- **Grado 5.** Solo si cabe: sin campos de giro forma cerrada (`higher_couplings_five`), con dos Monte Carlo (error < 10 % para entrar). Si no se hace, se dice qué costaría.
- **Unidades.** Se saca un g común: el coeficiente efectivo cúbico es C y el cuártico GST·λ con GST = 1,12 (el valor de `exact-higher`), con 1/n! por campo repetido. Los coeficientes que siguen sorteados conservan las dos leyes de abajo, de orden uno en estas unidades; esa normalización es un supuesto y se dice.

## Controles, antes de fiarse de nada

1. **Valores publicados.** E16B8B00F3E2 por el mismo camino general (misma función de construcción de campos, mismos programas): los 206 cúbicos y los 523 cuárticos de `data/e16b_couplings.json` (R7550). Pasa si la mayor diferencia es < 1e-6 en los de 0 y 2 campos de giro y < 1e-5 en módulo en los de cuatro. Si falla, se para.
2. **En cada contenido:** red covariante de rango 34 y determinante ±1; `Form.check`; dispersión entre imágenes y posiciones < 1e-5; cruce de canales con cuatro campos de giro < 1e-5; identidad gauge con **todos** los generadores de raíz (color, débil y todo el grupo oculto, incluidas las raíces ocultas con hipercarga): < 1e-8 en cúbicos, < 1e-5 en cuárticos; control de sensibilidad: un signo cambiado debe romperla.
3. **En las etiquetas:** residuo del ajuste de los valores exactos a los invariantes ocultos de `e62f_set_rules.py` < 1e-6 del mayor coeficiente del producto (es la invariancia bajo todo el grupo oculto, con multipletes enteros, comprobada con las matrices de subida de las etiquetas, que no son las de la amplitud). Además: cuántos monomios permite una lista y no la otra.
4. **Regla de ceros** contra los cuárticos exactos del propio contenido: ningún cero falso. Si hay uno, la regla no se usa en ese contenido.

Un control que falla se dice primero y para lo que depende de él.

## Hasta qué grado es real W

Por contenido y carácter: monomios de W por grado, y de ellos exactos, cero por regla, Monte Carlo, sorteados (y por qué: grado, seis campos de giro, oscilador, sin mirar). «W real hasta grado d» = d es el mayor grado en el que no queda ningún monomio sorteado.

## Qué significa sobrevivir, moverse o morir

Desde cada punto guardado (0D0A9B9832EE: los cinco candidatos 6,0, 4,0, 5,0, 7,0, 7,1 del carácter 41; 0EF54B38C4FD: el punto 2,0 de `wide2_chosen_0EF54B38C4FD_step1.jsonl` y el 3,0 del archivo principal), con el mismo sorteo por encima del grado 4:
- **V del punto viejo con el W real** (un número; se espera grande).
- **Seguimiento:** homotopía en los coeficientes de sorteados a reales en 10 pasos o más, resolviendo F = D = 0 en cada paso, sin fijar el soporte (los vevs que se van a cero se apagan).
- **Sobrevive:** llega a un cero certificado con el mismo soporte y distancia relativa |Δx|/|x| < 0,1. **Se mueve:** cero certificado con distancia mayor o con otro soporte (se dice cuál y qué materia cambia). **Muere:** el seguimiento no llega y tampoco 60 arranques perturbados desde el punto; se anota «no encontrado desde ese punto», que no es «no existe».
- Además, **búsqueda nueva** con el W real: `wide2_chosen.zeros`, al menos 2 sorteos de lo que queda sorteado y 150 arranques cada uno, ordenando primero por grupo exactamente el del Modelo Estándar.

**Certificado (M):** V < 1e-50 a 90 cifras y cada ecuación F y D por debajo de 1e-30 de la suma de los módulos de sus términos. **Grupo (E):** exactamente SU(3) × SU(2) × U(1): ningún vector con carga del Modelo Estándar sin romper y ningún U(1) de más sobre campos con carga; las raíces ocultas con hipercarga van con multipletes enteros (R7738). **Serie:** mayor |x| y suma de módulos de los términos de F por grado.

## Puntuación

Las 13 comprobaciones de `local-wide2-chosen` con sus umbrales, sin cambios, sobre el mejor cero certificado con el grupo correcto de cada contenido:
- entradas de masa y Yukawa de grado total 3 y 4 con su valor exacto donde se haya calculado; las demás sorteadas con **dos leyes**: (A) la de la base (normal más ±0,5) y (B) módulo logarítmico uniforme entre 1/3 y 3 con signo al azar; 4 sorteos de cada una;
- recuento de masas en multiprecisión: valores singulares con mpmath a 50 cifras, «sin masa» por debajo de 1e-30 del mayor del bloque; estados neutros sin masa contados ahí (40 cifras o más), nunca con un umbral de doble precisión;
- se dan aparte: (a) direcciones planas reales que no son gauge (lo que elige el punto), (b) números puestos a mano (pares sin masa al orden coherente, μ si se ajusta, los 3 comunes), (c) estados ligeros que la puntuación deja fuera (neutros sin masa, generadores ocultos sin romper);
- resultado: «N elegidos contra M reproducidas» y, al lado, «W real hasta grado d».

## Veredictos

Solo (E) o (M) apartan, y un punto, no un contenido. «No encontrado» lleva su alcance. Se dirá qué frases de `local-wide2-chosen` cambian.

## Presupuesto y límites, dichos de antemano

- Un proceso de cálculo a la vez; corte propio a 195 MB de bytes privados en cada programa; `OPENBLAS_NUM_THREADS=1`.
- W cortado a grado 8, como la base. Kähler canónico. Sin umbrales de cuerda nuevos.
- Lo que no toque: los contenidos de la otra sesión, salvo leer sus números publicados como control.
- Si el paso a las etiquetas no cierra (control 3), el trabajo se da en la base de la amplitud solo para W neutro y se dice.
