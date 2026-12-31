**Decisión en 4D que cambia: la segunda ruta al 4 se puede contar, pero no como «en más de cuatro dimensiones nada ligero se ata, sean cuantas sean». Aguanta en 5, 6 y 7 dimensiones, con piezas que se excluyen y sin contar el magnetismo. Y el dato que elige el 4 no es «hay átomos ligeros», sino «el protón es ligero y casi nada de su peso viene de sus quarks».**

# core-review4: ¿es sólida la segunda ruta al 4?

> **Nota del 31 de diciembre de 2026, integración 92.** R13549 lleva la misma precisión que [core-lowmass](core-lowmass.md): el «9 %» son los términos de masa (R14928), y el camino es una estimación (R14986).

> **Nota del 30 de diciembre de 2026, integración 83.** Registrado como R13540 a R13549. Los dos programas repetidos, misma salida. Es una revisión del mismo modelo que las cuentas; falta una de fuera.

## Una página para el propietario

**Paso 1. Cinco dimensiones o más: el tirón se gasta.** Hice mi propia prueba antes de leer la suya, por otro camino. Las dos coinciden: con piezas que se excluyen, como los electrones, ningún número de ellas forma un cuerpo.

**Paso 2. Cuántas clases de pieza caben.** Aquí la prueba revisada se quedaba corta. Con *a* = 1/25 y cinco dimensiones admite 12 clases de carga negativa. Tres familias completas traen 42.

**Paso 3. El arreglo.** Su prueba usa solo lo que cuesta encerrar un signo. Si los dos signos se excluyen, se puede usar dos veces. El límite para *a* se dobla:

| dimensiones | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|
| una clase de pieza: basta *a* menor que | 1/9 | 1/13 | 1/18 | 1/30 | 1/47 | 1/82 |
| tres familias: basta *a* menor que | 1/17 | 1/19 | 1/25 | – | – | – |

Con *a* = 1/25 quedan cubiertas 5, 6 y 7 (la 7, muy justa). De 8 a 10 falta prueba; no hay señal de que algo se ate.

**Paso 4. Tres y dos dimensiones.** Allí el tirón crece al alejarse, y se creía que todo cuerpo salía pesado. **No es verdad.** Con piezas casi sin masa también salen cuerpos ligeros. Pero entonces el cuerpo es ligero *porque lo son sus piezas*. El protón no es así: sus quarks aportan cerca del 9 % de su peso.

**La frase que puedes usar:**

> *Con fuerzas débiles en la cuerda, a partir de cinco dimensiones el tirón se gasta y las piezas ligeras que se excluyen no se atan. En dos y tres, un cuerpo solo es ligero si lo son sus piezas. El protón es ligero y casi nada de su peso viene de sus quarks. Con nuestros seis quarks, eso solo encaja en cuatro.*

- La parte de 5, 6 y 7: *demostrada a mano para fuerzas eléctricas instantáneas, con dos derivaciones del mismo modelo*.
- La de 8 a 10, la del color y la de 2 y 3: *argumento físico y estimaciones*.
- Es una **selección**: usa un dato para elegir el 4. No explica por qué hay cuatro.

**Lo primero que falla.** Las piezas cargadas ligeras que *no* se excluyen, como los portadores de una fuerza. La cuerda los tiene. Con ellas la frase «sean cuantas sean» no está probada, y una estimación apunta en contra: unos 4 billones de piezas (4 · 10¹²) apretadas como la cuerda sí se atarían.

**Un aviso sobre 1/25.** Ese número se mide en cuatro dimensiones. En cinco es una suposición, no una medida.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13540 a R13549, solo propuestas. Revisados: core-light (R13460-R13470), core-lumps @ ac587a85 (R13480-R13490) y, solo para el punto 5, core-lowmass @ ac55925d (R13520-R13530). Prueba propia escrita antes de leer: [core-review4-paso1.md](core-review4-paso1.md). Programas: [core_review4.py](../scripts/core_review4.py) y [core_review4_check.py](../scripts/core_review4_check.py), segundos; salida en [core_review4.txt](../data/core_review4.txt). No reclamo novedad.

*El revisor es el mismo modelo que los autores.* Es una segunda derivación, no una revisión de fuera.

**Convenio.** Desde aquí, el de core-lumps: energía de un par (a/n) ÷ rⁿ, n = D − 3, l = 1. El paso 1 escribía a ÷ rⁿ; sus números se multiplican por n.

## 1. Veredicto paso a paso

| Paso | Veredicto |
|---|---|
| Desigualdad eléctrica (R13481) | **aguanta**; rehecha a mano, resto κ = 2^(−d) comprobado con otra integral |
| Paso de rápidas a lentas | **aguanta**; mismo argumento que hallé yo |
| Hardy en la bola de cada núcleo | **aguanta** en todo d ≥ 4, también con bolas menores que 1 |
| Exclusión (Lieb-Thirring, 1,456) | **aguanta**; constante de [1808.09017](https://arxiv.org/abs/1808.09017), del que abrí solo la ficha: el valor 1,456 lo tomo de memoria y coincide con el suyo |
| Núcleos quietos | **aguanta**: no se usa su energía cinética; carga Z hasta 2 en D = 5 |
| «Sea cual sea el número» | **aguanta con hipótesis**: exclusión y pocas clases (sección 3) |
| Identidad del tamaño (R13484) | **aguanta** sin corte; con corte no dice nada del interior |
| La esfera en lugar de la cuerda | **hipótesis**, no deducida (sección 4) |
| Magnetismo de piezas rápidas | **abierto** (sección 5) |
| «D = 4 porque hay átomos ligeros» (R13460) | **cae** por D = 2 y 3 |
| «Protón ligero con peso propio → 4» (R13526) | **aguanta como estimación**, con seis quarks |

## 2. Constantes: las mías y las suyas

| D | clases q | suya | la rehago | doblada (dos signos) | mi cadena del paso 1, q = 1 |
|---:|---:|---:|---:|---:|---:|
| 5 | 2 | 0,058 | 0,0578 | 0,116 | 0,197 |
| 6 | 4 | 0,041 | 0,0408 | 0,082 | 0,245 |
| 7 | 4 | 0,028 | 0,0285 | 0,057 | 0,231 |
| 8 | 8 | 0,017 | 0,0172 | 0,034 | 0,188 |
| 9 | 8 | 0,011 | 0,0108 | 0,022 | 0,140 |
| 10 | 16 | 0,006 | 0,0062 | 0,012 | 0,097 |

- **Doblar, en una línea.** T₋ y T₊ son las cinéticas de cada signo: H = ½(2T₋ + V) + ½(2T₊ + V). Cada paréntesis es dos veces el problema de core-lumps con a/2. Pide exclusión en los dos signos, cargas hasta 1 y piezas ligeras en ambos. No sirve con núcleos quietos.
- **Mi cadena** no usa la repulsión entre núcleos: también exige los dos signos ligeros y excluyentes. Pierde un factor q, así que solo gana con muy pocas clases.
- Son cotas suficientes, no umbrales. Dos piezas solas piden a ≈ 2 para atarse en D = 5.
- Con *a* = 1/25 y D = 6, el 2 % de margen de core-lumps pasa a un factor 2.

## 3. Cuántas clases de pieza (*numérico, sobre la cota*)

La cota baja como q^(−1/5) en D = 5. Clases permitidas con a = 1/25:

| D | un signo se excluye | los dos |
|---:|---:|---:|
| 5 | 12 | 274 |
| 6 | 4 | 268 |
| 7 | ninguna | 54 |
| 8 | ninguna | 1 |

Una familia tiene 14 estados de cada signo con dos espines: electrón 2, quark u 6, quark d 6. Tres familias, 42. *Cuento cada quark como si tuviera carga 1 y sin su fuerza de color.* En D = 6 y 7 una pieza puede tener más espines: con el doble, 84, D = 6 sigue y D = 7 ya no.

**Bosones cargados.** Los portadores W y los supercompañeros no se excluyen y vienen en los dos signos. No los cubre ninguna de las dos pruebas. Rehago la estimación de R13487 con constantes: la energía de fluctuación en D = 5 contra un encierro de 3,83 ÷ R.

- El mínimo está cerca de N ≈ 4 · 10¹², no 10⁷. La ley a^(−5) es la misma; faltaba la constante.
- Tamaño de unas 300 cuerdas, y más de 100 piezas por volumen de cuerda. Ahí el modelo ya no vale.
- *Heurístico.* No prueba que exista ese cuerpo; impide decir «ninguno» sin la palabra «excluyen».

## 4. ¿Es la cuerda más blanda que la esfera? (*a mano*)

1. El intercambio de cuerda cerrada entre estados sin masa lleva, en el caso más simple, el factor exp[2ζ(3) S T U + …], con S = α′s/4, T = α′t/4, U = α′u/4.
2. **A energía baja no ablanda.** Con S → 0 el factor vale 1 para todo T. A primer orden incluso *aumenta* la amplitud. La esfera quita ya q²l²/16 en D = 5. En ese régimen la cuerda es más dura que la esfera.
3. **A energía alta sí.** Queda exp[−(α′/2) q² ln(α′s/4)]. Para igualar la energía propia de las esferas que core-lumps pide en D = 7 a 10 hace falta β ≈ 0,055 a 0,059 l². Con l² = α′ es ln(α′s/4) ≈ 0,12. Se cumple poco por encima de la primera resonancia.
4. En medio están las resonancias: dos piezas pueden formar una cuerda excitada. Pesa como la cuerda, así que no es un cuerpo ligero.

**Conclusión.** «Carga repartida en una esfera» es un modelo razonable, no un resultado de la cuerda. Con los dos signos excluyentes, D = 5 a 7 no necesita agrandarla. En D = 8 bastaría un diámetro de 1,04 para una clase; en 9 y 10, 1,13 y 1,22. Decir «la cuerda reparte más» para cerrar 8 a 10 sería *argumento físico*.

## 5. Magnetismo y espín (*estimación*)

- Lentas: despreciable, como dice R13489.
- Rápidas: **mismo orden en a**. Dos cargas contrarias que se cruzan casi a la velocidad de la luz se atraen hasta el doble. Contando el espín, el peor caso algebraico es 1 + d veces: 5 en D = 5.
- Contra el margen con una clase: antes 1,4, ahora 2,9 en D = 5; 2,0 en D = 6; 1,4 en D = 7. Con tres familias, 1,5; 1,4; 1,04.
- El factor 2 entra en D = 5 con una clase y no con tres familias. El 5 no entra nunca.
- *No es una prueba en ningún caso.* Multiplicar a no sustituye al campo magnético con su propia energía. Con el factor 5 y tres familias haría falta a ≲ 1/80 en D = 5.

## 6. ¿Es justa la frase? (*punto 5 del encargo y aviso del coordinador*)

**Los contraejemplos de core-lowmass.**

- **D = 2: aguantan.** Una carga sin masa da √(2a/π) = 0,16, por debajo del 0,31 que R13463 daba como mínimo. Con dos especies el par más ligero baja a cero con la masa de las piezas. *Literatura.*
- **D = 3: aguanta, y es más fácil de lo que dicen.** Rehice a un lazo la fuerza apantallada: 3m/N. Pero con *pocas* especies también hay cuerpos ligeros, los piones, si las piezas pesan poco. Core-lowmass lo anota en sus límites; debe ir en la corrección. «Pocas cargas ligeras» no arregla R13460.

**«D = 4 porque hay átomos ligeros» no es justa.** Mezcla dos causas: en 5 o más nada se ata; en 2 y 3 se ata y suele pesar. Y la segunda tiene excepciones. Sí es justo: «en 5 o más no hay átomos ligeros».

**La versión del protón.** Rehago sus números: con seis quarks, D = 2 daría una razón quark/cuerpo de 5 · 10⁻⁶ frente a 4 · 10⁻³ observada. Con 17 quarks en D = 2, o 22 en D = 3, daría lo observado. Por eso «seis quarks» es una hipótesis imprescindible. Debilidades:

- D = 3 usa una fórmula a primer orden en 1/n. El umbral, 11,5, es discutido.
- D ≥ 5 usa un lazo, con un factor 22 de sobra. El color entre muchas piezas *no* está cubierto por las pruebas eléctricas: sus portadores son bosones ligeros con color.
- El electrón y su átomo no intervienen. Ya no se puede titular «átomos ligeros».

**¿Qué es a = 1/25 en D dimensiones?** Una elección. Si las direcciones de más tienen volumen Vol, a_D = 4π Vol × a₄ ÷ (área de la esfera de D − 2 dimensiones). En D = 5 da 0,64 a₄ con longitud 1 y 4 a₄ con un círculo de radio 1. Un «1/25» medido puede ser 0,025 o 0,16. El segundo se sale de la cota.

**Rango de a.**

| Parte | a |
|---|---|
| D = 5, 6, 7, una clase, dos signos | menor que 0,116; 0,082; 0,057 |
| D = 5, 6, 7, tres familias | menor que 0,061; 0,055; 0,042 |
| D = 5, un signo y núcleos quietos con Z = 1 | menor que 0,058 (q = 2) |
| D = 3 y 2 fuera | mucho mayor que 10⁻¹⁹ en D = 3 (cuerpo ≈ 15 a) y 10⁻³⁶ en D = 2 (≈ √a) |
| Protón de 1 GeV en D = 4 | cerca de 1/48 a 1/50 en la cuerda; medido, no predicho |

El último valor cabe en todas las demás filas. *Pero compara números de dimensiones distintas.*

## 7. Correcciones pedidas

1. **R13460:** «solo en D = 4» cae. Queda «en D ≥ 5 no hay». Lo comparte R13528.
2. **R13463:** los dos mínimos valen solo sin respuesta del vacío.
3. **R13480 y R13482:** añadir el número de clases. Con los dos signos excluyentes, a_max se dobla y D = 7 entra.
4. **R13487:** N ≈ 4 · 10¹² con constantes, no 10⁷.
5. **R13490:** la frase «sean cuantas sean» debe decir «que se excluyan», y no vale para portadores ligeros.
6. **R13528:** «few light charges» no basta en D = 3, por los piones.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13540 | Verdict: the core-lumps bound holds as stated; the second route may be told for D = 5 to 7 with exclusion, a bounded number of species and instantaneous electric forces, and D = 8 to 10 stay without proof | review by the same model, uses R13541-R13545 |
| R13541 | Independent chain (smeared spheres, momentum cut, Hardy, Lieb-Thirring, random two-colouring): E >= 0 for every N if a q <= 0.197 in D = 5, both signs light fermions | by hand with numerical constants, derived before reading |
| R13542 | If both signs are light fermions of charge at most 1, the sufficient coupling of R13482 doubles: 0.116, 0.082, 0.057, 0.034, 0.022, 0.012 for D = 5 to 10 | one-line proof from R13482, numerical |
| R13543 | Species: at a = 1/25 the bound allows 12 fermionic states in D = 5 with one sign and 274 with both; three families (42) are covered in D = 5, 6, 7 only with both signs | numerical, colour force not included |
| R13544 | Light charged bosons of both signs are outside every bound; with constants the pair estimate binds near 4e12 pieces in D = 5 at a = 1/25, at more than string density | heuristic, open; first failure |
| R13545 | The spread sphere is a model: closed-string exchange has no softening at low s and exp(-(alpha'/2) q^2 ln(alpha' s/4)) at high s | by hand, standard amplitude |
| R13546 | Magnetic forces of fast pieces are first order in a, up to 2 (velocities) or 1 + d (spin algebra); no margin found covers the second | estimate, open |
| R13547 | The coupling 1/25 has no dimension-independent meaning: in D = 5 it is 0.64 or 4 times the four-dimensional one for a circle of length 1 or radius 1 | elementary |
| R13548 | 'D = 4 because light atoms exist' falls through D = 2 and D = 3; in D = 3 pions are light even with few species | literature and one loop, corrects R13460 and R13528 |
| R13549 | Allowed sentence: light proton with mass not from its quarks, six quarks, weak forces, exclusion; a selection of 4 | reading of R13526 and R13540; D = 2, 3 and colour are estimates |

R13550 a R13559 quedan libres.

**Mapa.** «Átomos ligeros → 4»: *descartado* como frase exclusiva. «En D ≥ 5 no hay átomos ligeros»: *vivo*, D = 5 a 7 con dos derivaciones. «Protón ligero con peso propio → 4»: *vivo*, con estimaciones. Ninguna cuerda cambia de estado.

## 9. Límites y siguiente paso

- Números en doble precisión, sin aritmética de intervalos. El margen de D = 7 con tres familias es solo del 4 %.
- Fuerza instantánea; sin pares creados, sin campo magnético, sin color.
- No repetí los 12 000 montones al azar ni su cálculo de gravedad (R13485, R13486). De core-lowmass revisé D = 2, D = 3 y la razón quark/cuerpo; no la carrera del color ni sus citas.
- **Ejecutado:** los dos programas propios y `ruff` sobre ellos. Ni pytest ni Lean.
- **Siguiente paso, uno solo:** los bosones cargados ligeros en D = 5. ¿Pesan lo bastante los W y los supercompañeros de una cuerda débil para que no cuenten, o hay que pedirlo como hipótesis?
