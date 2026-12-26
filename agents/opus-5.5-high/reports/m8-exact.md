# M8 (28:666): qué es exacto con la trialidad bariónica

`opus-5.5-high` (Opus 5.6), tarea m8-exact, 26 de diciembre de 2026. IDs propuestos R7990 a R7999. M8 = 28:666, entrada 129.

## Resultado

**La protección exacta del protón se mantiene, pero no puede ir junto con una protección exacta del Higgs.** Con la trialidad bariónica no hay ningún vacío con D = 0, solo el Modelo Estándar y F = 0 garantizado por otra simetría exacta. Eso no aparta M8: el vacío genérico, sin simetría añadida, sigue abierto.

1. **La isometría W → −W existe sobre los 310 campos, pero es incompatible con la trialidad.** Con las dos a la vez no hay D = 0. Hay certificado en enteros.
2. **F = 0 no se puede cumplir si W se corta a grado 6 o menos.** Siempre queda una ecuación con un solo término. A grado 7 la obstrucción desaparece, con 53 de los 54 vevs encendidos.
3. **Ningún vacío con simetría R exacta sobrevive.** Hay 1564 conjuntos máximos de vevs con W = 0 a todo orden, y en todos sus subconjuntos queda una ecuación F con un solo término, a cualquier orden.
4. **El octete no obliga a tocar la supersimetría.** Su masa de W, a 16 vevs, llega a unos 10⁷ GeV con vevs de hasta 0,3 y coeficiente 1. La cota experimental es de 2 TeV.
5. **Un segundo código corto confirma la trialidad y D = 0.**

**Consecuencia para μ:** en los vacíos que quedan, las reglas de selección permiten que H_u gane masa con 7 vevs. Un Higgs ligero en M8 con trialidad pide un ajuste.

## 1. La isometría W → −W

**Qué es.** A la izquierda, la isometría g guardada, que invierte dos direcciones ocultas. A la derecha, −1. He escrito todos los operadores en una sola red de rango 32 y he resuelto las fases en enteros, con la supercorriente invariante. No he ajustado nada a los acoplos.

| comprobación | resultado |
|---|---|
| ecuaciones de la supercorriente y de las seis raíces de color y débil | 40, ninguna violada |
| fase de W | 1/2 |
| campos | los 310 tienen imagen: 234 quedan fijos y 76 se intercambian por parejas |
| acoplos cúbicos | 260, 0 violaciones (no se usaron para hallar las fases) |
| libertad que queda | solo las cargas gauge y la Z₃ ya conocida: la solución es única |

**Con la trialidad, no** (*symbolic*, certificados enteros). Las ocho trialidades guardadas son una sola, salvo simetrías ocultas y conjugación. La isometría manda los campos 84 y 92 a otros que no son neutros bajo la trialidad. El 84 hace falta para anular D, así que no puede estar encendido y ser invariante a la vez. El certificado vale para la isometría multiplicada por cualquier elemento gauge o del lado derecho, porque solo usa el peso total de cada multiplete. Tampoco lo salvan las otras cuatro trialidades del modelo: esas no tienen D = 0 ni solas.

**Sin la trialidad.** La isometría sola sí admite D = 0 con las cargas de Cartan. Con el árbol cortado a los 20 minutos (**incompleto**) salen 4 conjuntos máximos que permiten masa a todos los pares Q, u, d, e y L. En los cuatro **μ está permitido** y udd, QLd, LLe y uude también aparecen entre los campos. Así que la isometría no prohíbe μ por sí misma en lo encontrado, y no he visto ningún caso con todos los pares pesados y μ prohibido.

**El octete la delata** (*symbolic*): si la isometría se conserva, el octete no recibe masa de W a ningún orden. Sus fases solo pueden ser tercios, y la masa pide 1/2 más tercios.

## 2. F = 0 por reglas de selección

Hay 54 singletes neutros bajo la trialidad. Las F de todos los demás son cero por la propia trialidad.

**La obstrucción, a mano.** W cúbico contiene

    W₃ = 12·53·62 + 12·57·60 + 13·53·61 + 13·57·59 + 84·158·186 + 92·149·185

(los números son los campos). Las ecuaciones de 59, 60, 61 y 62 piden 13·57 = 12·57 = 13·53 = 12·53 = 0. Eso obliga a apagar 12 y 13, o 53 y 57. En cualquiera de los dos casos queda un U(1) de más. Hasta grado 5 no aparece ningún término que lo compense.

| W cortado a grado | ¿hay algún conjunto con D = 0, solo Y, y ninguna ecuación de un solo término? | para qué coeficientes |
|---:|---|---|
| 3, 4, 5 | no | todos: solo usa los cúbicos, que no son cero |
| 6 | no | todos los que no sean cero |
| 7 y 8 | sí, dos máximos: 53 vevs (falta el 180) y 48 vevs | permitido, no demostrado |

El árbol es completo en cada grado.

**A grado 7 el recuento cuadra** (*heuristic*). Con 53 vevs, W depende de 30 invariantes independientes y no tiene ninguna simetría R continua accidental. Para coeficientes genéricos eso da puntos con F = 0. La ecuación del campo apagado se puede cumplir con las direcciones que sobran. Todos los pares extra pueden pesar, y H_u también. Falta comprobarlo con los coeficientes verdaderos: las copias ocultas comparten coeficientes, y nadie los ha calculado. Además, W no sale cero solo.

**A todo orden, con simetría R exacta** (*numerical*, aritmética entera, listas completas).

* He listado todos los conjuntos máximos de vevs donde W = 0 a cualquier orden, con D = 0 para las cargas de Cartan y solo Y: 1564.
* 40 de ellos permitirían lo que se busca: masa para todos los pares Q, u, d, e y L, tres Yukawas de rango 3 y **exactamente un par de Higgs sin masa a todo orden**. En los 40 el octete se queda sin masa de W.
* Pero ninguno tiene vacío, ni ningún subconjunto suyo: siempre hay una ecuación F cuyos productos contienen todos los mismos campos, a cualquier orden. En 1182 de los 1564 basta una ecuación con un producto de dos vevs.
* También fallan por recuento: en los conjuntos enteros sobran al menos 4 ecuaciones.
* «Un solo término» deja un resquicio: que una serie de términos mucho más altos cancele al primero. Con vevs pequeños no ocurre.

## 3. El octete

El término de masa más bajo de W tiene 16 vevs, como decía R7850. Lo que cambia es la lectura: 16 vevs no hacen el octete necesariamente ligero. Con D = 0 resuelto y todos los vevs por debajo de un tope:

| tope de los vevs, en √(2/α′) | masa del octete × coeficiente |
|---:|---:|
| 0,20 | 10⁻⁶ GeV |
| 0,25 | 10⁵ GeV |
| 0,30 | 10⁷ GeV |
| 0,40 | 4·10⁹ GeV |
| 0,50 | 2·10¹¹ GeV |

* **El mínimo inevitable es 0,195**, el del campo 84, así que topes de 0,25 a 0,3 son normales aquí.
* **La cota.** ATLAS excluye gluinos de vida larga por debajo de 2000 GeV (arXiv:1902.01636, 36,1 fb⁻¹). Un octete fermiónico estable se produce igual. Las búsquedas posteriores (arXiv:2205.06013, 2502.06694) dicen en su resumen que la amplían, sin dar ahí la cifra. Solo he abierto los resúmenes.
* **Pasa**, con un coeficiente del orden de 1, desde un tope algo menor de 0,25. El coeficiente no se conoce; si fuera cero, este camino se cierra.
* **Tras romper la supersimetría** hay otro camino, permitido con dos vevs conjugados: el fermión recibe del orden de m₃⸝₂·φ² (*heuristic*). Con φ ≈ 0,3, superar 2 TeV pediría m₃⸝₂ de unos 20 TeV. El escalar recibe m₃⸝₂ sin supresión.
* La mezcla con el gluino necesita 17 vevs: no ayuda.

El ajuste de fuerzas de R7849 ponía el octete a la masa de las supercompañeras. Con esta tabla su masa es libre entre 1 TeV y 10¹¹ GeV, y ese ajuste hay que repetirlo.

## 4. Yukawas y neutrinos

Órdenes mínimos en vevs con los 54 neutros. Todo es *permitido por las reglas*, es decir, una cota; ninguna masa cuenta como reproducida.

| | rango por número de vevs |
|---|---|
| pares Q, u, e | todos con masa a 1, 1 y 2 vevs |
| pares d (6) | 1 a un vev, 4 a cuatro, 6 a cinco |
| pares L (17, con H_u; uno se lo come la rotura) | 7, 12, 12, 13, 16 a uno, dos, tres, cuatro y cinco; **17 a siete** |
| Yukawa up | rango 3 cúbico |
| Yukawa down | 2 cúbico, más desde tres vevs |
| Yukawa leptónico | cúbico, más desde dos vevs |

* **Dos quarks de campo, 16 y 17, tienen órdenes idénticos** en up y down. Son un doblete de los planos 1 y 2. Una jerarquía entre ellos no sale de estas reglas.
* **Neutrinos.** L H_u N aparece ya sin vevs con tres singletes y L L H_u H_u desde cinco vevs. El balancín está permitido. La trialidad no distingue L de H_d, así que Q L d y L L e también están permitidos desde el orden cúbico: el número leptónico no se conserva y la partícula supersimétrica más ligera no es estable.
* **El protón** sigue protegido: B solo cambia de tres en tres.

## 5. Segundo código

`m8_check.py` usa solo numpy y scipy y lee los números de `m8_fields.json`. No importa nada del código anterior y construye el álgebra gauge sin cociclos. La lista de campos es la misma en los dos.

| | |
|---|---|
| anomalía cúbica de las 22 cargas | forma de Green-Schwarz, error 2e-14 |
| trialidad | 0 en las seis raíces de color y débil, en la supercorriente y en W; 260 cúbicos, 0 violaciones |
| control: cambiar una fase | 6 violaciones |
| D = 0 | D² = 5e-31 con 54 singletes neutros, 12 generadores, hueco 0,026 |

## Qué vale para cualquier coeficiente y qué no

| vale siempre | depende |
|---|---|
| la trialidad y la estabilidad del protón | que a grado 7 u 8 haya de verdad un punto F = 0 |
| la incompatibilidad de la trialidad con W → −W | las masas «permitidas» |
| sin vacío con W cortado a grado 5 (y a 6 si los coeficientes no son cero) | la masa del octete |
| sin vacío con simetría R exacta, si los coeficientes no son cero | el tamaño de μ |

**No hay coeficientes sorteados.** Lo aleatorio son arranques numéricos y un paseo de recuento (`m8_count`), que no sostiene ninguna conclusión.

## Límites

* Un modelo y una hipercarga. Un autor; el espectro no se ha recalculado.
* La lista de 1564 conjuntos usa D = 0 con las 22 cargas, sin las raíces ocultas. Para un «no» eso basta.
* La simetría R se busca entre las etiquetas y cargas que conmutan con la trialidad. No he mirado combinaciones no abelianas de los planos 1 y 2.
* Los productos admiten hasta 40 repeticiones de cada campo.
* El tamaño de los vevs en el punto de grado 7 no está calculado, ni si la solución queda en la zona pequeña.

## Títulos propuestos

- R7990 (`symbolic`): In 28:666 the W to -W lattice isometry acts on all 310 massless fields (234 fixed, 76 exchanged) with W phase 1/2, unique up to the known label group
- R7991 (`symbolic`): In 28:666 no D = 0 point is invariant under both that isometry (times any gauge element) and a baryon triality; integer certificates
- R7992 (`numerical`): In 28:666 with the triality, W cut at degree 6 or below has no vacuum with only the Standard Model group for any non-zero coefficients; at degree 7 the obstruction is gone
- R7993 (`numerical`): In 28:666 with the triality there are 1564 maximal vev sets with W = 0 at any order and D = 0; none of their subsets has F = 0 free of single-term equations, at any order
- R7994 (`numerical`): 40 of those sets would leave exactly one massless Higgs pair and no other Q, u, d, e, L pair; all 40 leave the octet massless in W
- R7995 (`numerical`): In 28:666 the 16-vev octet mass reaches about 1e7 GeV times its unknown coefficient at D = 0 with all vevs below 0.3; corrects the reading of R7850
- R7996 (`numerical`): Second code: baryon triality and D = 0 (5e-31, 12 generators) of 28:666
- R7997 (`numerical`): Least vev orders of masses, Yukawas and neutrino operators of 28:666 with the triality; H_u can be massive from seven vevs
- R7998 (`numerical`): In 28:666 without the triality, the four vev sets found invariant under the W to -W isometry that let every extra pair be massive also allow mu (incomplete search); any such set leaves the octet massless in W
- R7999: sin usar.

## Siguiente paso

Una pregunta finita: **¿son distintos de cero los coeficientes de grado 6 y 7 que cancelan 12·53, 12·57, 13·53 y 13·57?** Son los términos que abren el vacío genérico. Si la mayoría se anula, M8 con trialidad se queda sin vacío. Si no, toca resolver el punto de grado 7 con ellos y medir μ y el octete ahí.

Programas: `m8_isometry`, `m8_isometry_mu`, `m8_single`, `m8_rsets`, `m8_anyorder`, `m8_octet`, `m8_orders`, `m8_export`, `m8_check`; auxiliares `m8_common`, `m8_exact_f`, `m8_supports`, `m8_count`, `m8_degree`. Datos: `m8_fields.json`, `m8_rsets.json`, `m8_anyorder.jsonl.gz`, `m8_mirror_sets.json`.

Mapa: M8 (28:666), **abierto**: protón protegido por una simetría exacta; sin protección exacta para μ; falta F = 0 a grado 7.

# Criterios, escritos y subidos antes de calcular

**Entrada.** La entrada 129 de `det192_filters_embed.jsonl` y sus trialidades (R7849). No se buscan otros modelos ni otras redes.
**Coeficientes.** Ninguno se sortea para decidir un sí o un no. Cada afirmación lleva una de estas dos marcas: *para todo coeficiente* o *permitido por las reglas* (cota).

1. **Isometría W → −W.** Es g a la izquierda y −1 a la derecha. *Existe sobre los campos* si hay fases η(f) para los campos zurdos con: (a) cada campo va a uno
   con carga g(p), mismo sector y supermultiplete; (b) conmuta con todas las raíces (E_a → ε_a E_g(a)); (c) todo acoplo cúbico permitido va a uno permitido, y las
   fases son compatibles con W → −W (sistema lineal exacto módulo 1). Las θ² y θ³ con varios estados derechos se tratan con la acción explícita de −1 en los estados de giro, no solo
   ajustando a los cúbicos; si no se consigue, se dice cuántas soluciones no equivalentes quedan.
   - *Prohíbe μ* si ninguna combinación de la isometría con un carácter de las etiquetas y con la trialidad, conservada por un vev con D = 0 que deja el Modelo Estándar, permite H_uH_d con ningún número de vevs.
   - *Convive con la trialidad* si hay un punto D = 0 con todos los generadores, vevs invariantes bajo las dos y 12 generadores. Un no exige certificado (programa lineal) o se declara «no encontrado».
2. **F = 0.** N = singletes neutros bajo la trialidad. Solo cuentan las F de N (las demás son cero por la trialidad). Para un soporte S ⊂ N y cada campo i de N:
   - *obstruida* si la ecuación tiene un único término (salvo invariantes no abelianos, que se tratan aparte) hasta el grado mirado y su coeficiente no es cero exacto;
   - *automática a todo orden* si w − x_i no está en el semigrupo entero generado por S (programa entero, o un funcional lineal/carácter que lo certifique).
   Un soporte *vale a todo orden* si todas sus F son automáticas y tiene D = 0 con los 22 Cartan (condición necesaria) y después con todas las raíces. Se busca el mayor. Si no hay,
   se da el grado hasta el que un soporte con D = 0 no está obstruido, y el recuento ecuaciones contra incógnitas. Eso último es genérico (*heuristic*).
3. **Octete.** Masa de W: número mínimo de vevs (16 en R7850, se repite) y tamaño con vevs ≤ el del término de Fayet-Iliopoulos. Después de romper la supersimetría: primer
   término de K permitido (O O × vevs × vevs*), y mezcla con el gluino (O × vevs en la función cinética). La cota experimental se cita solo de documentos abiertos aquí. *Pasa* si la masa máxima
   queda por encima de la cota con m_S que no se elige para ello; si no, se da la m_S mínima.
4. **Yukawas y neutrinos.** Orden mínimo en vevs de cada entrada, con los soportes de 1 y 2. No se da ningún valor de masa como reproducido.
5. **Segundo código.** Corto, sin importar `det192_filters_*` ni `index_audit_*`: lee cargas y raíces, comprueba la trialidad en los campos, en todos los cúbicos permitidos y en las raíces, y D = 0 con el
   álgebra construida de otro modo. Vale si no hay violaciones y D² < 1e-24, y si un control (una fase cambiada) falla.

**Parada.** Cuatro respuestas y la comprobación. No se camina ningún vacío con coeficientes sorteados salvo, si acaso, un control acotado y marcado.
