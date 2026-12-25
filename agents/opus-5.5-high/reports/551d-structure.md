# 551D40AD725A, carácter 39: qué predice la estructura, sin sorteos

Tarea `551d-structure`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7670 a R7679 (solo propuestas). Sin PR.
**Este archivo contiene por ahora solo los criterios, subidos antes de calcular.** El resultado se escribirá encima; los criterios quedan
al final sin cambios y las desviaciones se dirán aparte.

---

## Criterios fijados antes de calcular

**Leído antes de escribirlos (abierto, no de memoria).** `reports/551d-climb.md` (rama `opus-5.5-high/551d-climb` @ 5832ea6a) y su guion
`climb_551d.py`; `reports/551d-chosen.md`; `reports/exact-higher.md`; `reports/rotation-conjecture.md` (teoremas A, B, C y sus
hipótesis); las entradas R7584, R7610, R7615, R7620, R7718, R7743 del registro; los guiones `a2cubed_51_check_rules.py` (reglas G, S, H,
P, N, I), `b565_walk.py` (tabla y física), `chosen_551d_solve.py`, `chosen_551d_descent.py`, `chosen_551d_couplings.py`,
`b565_descent_zeros.py`, `twist_phase_zeros.py` (cabecera), `e16b_couplings_zeros.py` (clase `Closure`); el tablón #857.
Hasta aquí solo se ha mirado la forma de la tabla (nombres y tamaños de los tensores). No se ha lanzado ningún cálculo de la tarea.

**Objeto.** Contenido 551D40AD725A, carácter 39, punto «seed 1 start 1 | joint descent» de `data/chosen_551d_cert_degree7_best.json.gz`
(38 de 62 campos encendidos; el cero de grado 7 confirmado por los dos códigos). Tabla: la de `551d-climb`
(`b565_walk.py table data/chosen_551d_class.json 0 T.pkl 10 8 7 6 7` con `RULE_I=exact`, más `climb_551d.py exact`), copiada de
`/tmp/551d-climb/X10k7.pkl`; se comprueba que sus cuentas de W son 16, 13, 10, 51, 107, 269, 608, 2780.

**Sorteos.** Ninguno nuevo como resultado. Solo «controles»: rangos genéricos calculados con números al azar (3 semillas, tienen que
coincidir entre sí y no pasar de la cota sin sorteo, que es el emparejamiento máximo de la matriz de entradas permitidas). Todo lo que
se llame predicción tiene que salir de: qué monomios existen, qué coeficientes son exactos, las cargas de los campos y los módulos de
los vevs del punto. Sin paseos ni descensos.

### 1. El conjunto decisivo

(a) Se vuelven a obtener las 12 ecuaciones de un solo término de grado 8 y sus 6 monomios (A, B y los cuatro lineales en un campo apagado);
tienen que coincidir con `551d-climb`. (b) «Campo crítico de un tipo de pareja» = campo encendido cuyo apagado baja el rango genérico de
la matriz de masas de ese tipo (Q, d impar, d par, L, e, octeto, W3), con términos de hasta 6 vevs (orden consistente a grado 8) y
también con todos los de la tabla (8 vevs). (c) Para cada subconjunto T de los 6 monomios («activos»: coeficiente no nulo; los demás se
suponen cero): todos los conjuntos mínimos de campos apagados (solo apagar, tamaño ≤ 4, por profundización iterativa como en
`climb_551d.obstruct`) tras los cuales no queda ecuación de un término a grado 8. Para cada uno: rangos genéricos de Q y d, y la prueba
D de cono (el vector de Fayet-Iliopoulos en el cono de las cargas de los campos que quedan, rango 14). **«T fuerza la pérdida»** si todos
sus arreglos mínimos (y todos los de tamaño ≤ 4) pierden rango en Q o en d, o no pasan el cono. **Conjunto decisivo mínimo** = el T más
pequeño que fuerza la pérdida; si hay varios del mismo tamaño se dan todos. Si ningún T la fuerza (existe un arreglo que conserva los
rangos), se dice así y se da el arreglo: entonces la pérdida no viene de las ecuaciones de un término sino de resolver las demás.
Los arreglos que encienden campos no se repiten (R7651, R7652 de `551d-climb`); se citan.

### 2. Los coeficientes de cuerda del conjunto decisivo (y de los 6 monomios)

Para cada monomio: (i) qué campos lo forman: sector de cada uno, número de campos de giro, osciladores; (ii) holgura de cada regla
(S, H con sus m_i, P, N); (iii) grupo oculto: si el monomio está solo en su invariante o atado a otros monomios por la raíz oculta (y con
qué cociente); (iv) simetrías discretas: W → −W (no existe en este contenido, R7612: se cita, no se repite); (v) la regla de ceros
barata (`b565_descent_zeros.zeros` sobre estas filas: regla de imágenes con 0 o 2 campos de giro, sumas de niveles con 4; con 6 u 8
campos de giro la regla no existe y se dice); (vi) el correlador: se intenta solo si el monomio tiene como mucho 4 campos de giro y la
maquinaria existente (`higher_couplings_amplitude`, `twist_phase`) lo admite a ese número de puntos sin escribir un integrador nuevo;
si no, se dice «fuera de alcance» y por qué. **Veredicto por monomio:** *cero exacto* (regla de ceros o simetría, se dice cuál),
*atado* (relación exacta con otro coeficiente), *no nulo calculado*, o *desconocido* (permitido por todas las reglas, valor sin calcular).
«Permitido» no se escribe como «no nulo».

### 3. Soporte truncado contra todos los órdenes

(a) Hipótesis del teorema C de R7584, una por una, sobre este contenido: grupo que actúa en los 62 campos (toro por SU(2)?), si cada campo
es singlete o doblete de un solo factor, si las reglas son una simetría diagonal (H1), grado suficiente (H2). Para H1 se cuenta, entre
los monomios invariantes gauge de grado 3 a 8, cuántos quita cada regla que no es un carácter (H con m < 0, P, N) frente a las que sí lo
son (S, H módulo 6). (b) Cuasi-homogeneidad: ¿existen pesos w con Σ w·n = 1 para todos los monomios de W hasta grado 10? (entonces
dW = 0 da W = 0 y vale el paso de Bertini). (c) Prueba sin sorteo de «ningún monomio invariante gauge entero encendido a ningún orden»:
existe un funcional lineal positivo sobre las cargas de todos los campos encendidos (programa lineal). Se aplica al soporte de 38 y a
cada arreglo de §1. (d) Por programación entera: los subsoportes máximos del de 38 con funcional positivo (enumeración completa si son
≤ 200; si no, los 200 primeros y se dice), con el cono D y los rangos de Q y d de cada uno. **«Obstrucción a todo orden dentro del
soporte»** = ninguno de esos subsoportes conserva los rangos; **«solo del corte»** = alguno los conserva. En los dos casos se escribe
qué sentido de «a todo orden» se usa (corte fijo, todos los cortes, serie sumada) y qué no se demuestra.

### 4. Simetría residual y texturas

(a) **Grupo residual exacto.** Etiqueta de cada campo: carga gauge (22 enteros), sector (módulo 6 y 3), r (módulo 6 por plano), y la
clase del momento derecho que usa la regla P si es un carácter. Grupo residual = caracteres del grupo de etiquetas que valen 1 en los 38
campos encendidos; se calcula con la forma normal de Smith (parte de torsión = simetría discreta; parte libre = U(1) sin romper, que
tiene que ser la del Modelo Estándar). (b) **Tres niveles de cero exacto** para cada entrada de MQ, Md, Me, ML, yu, yd, ye, MN, yn:
*simetría residual* (la etiqueta de la entrada no está en la red de los campos encendidos); *holomorfía* (está en la red pero no es suma
con coeficientes enteros no negativos: programa entero, que además da el número mínimo de vevs); *reglas sin simetría* (permitida por
los dos anteriores pero ausente de la tabla hasta su orden: «cero hasta k vevs», no «cero exacto»). (c) **Simetrías aproximadas:** lo
mismo con solo los campos de |vev| mayor que un umbral (10⁻¹, 10⁻², 10⁻³, 10⁻⁴): qué entradas quedan suprimidas por potencias de los
vevs pequeños. (d) **Texturas:** para cada entrada, el monomio dominante (mayor producto de |vev| en el punto, coeficiente tomado como
1 si no es exacto; el exacto si lo es), su número de vevs y su tamaño; y la matriz de Yukawas sobre los estados ligeros como potencias de
los vevs. Los valores singulares se estiman sin sorteo por emparejamiento de peso máximo (estimación tropical) y se comparan con un
control de 3 semillas y con las medianas ya publicadas (y_t = 0,891; charm/top 5,5e-4; up/top 1,7e-7; bottom/top 0,011; strange/bottom
0,21; down/bottom 4e-8; tau/bottom 0,12; mu/tau 8e-12; e/tau 2e-23). (e) Para neutrinos, electrón, muón y down: **qué los protege**,
con una de estas respuestas por partícula: *simetría residual exacta* (cero a todo orden en este soporte), *holomorfía*, *orden* (entra
a k vevs, con el tamaño que da el monomio dominante), *rango de las reglas* (sin simetría identificada), y qué campo apagado habría que
encender para darle masa. Los órdenes por encima del consistente (4 vevs para Yukawas, 5 para masas a grado 7) se marcan «tendencia».

### 5. La página final

Tres listas cortas: **predicho** (sale de la estructura sin ningún número al azar: ceros exactos, rangos, órdenes, cocientes),
**elegido** (lo que se puso a mano: soporte, vevs del punto, sorteo de W, masas) y **desconocido** (coeficientes sin calcular, Kähler,
convergencia). Cada predicción con su estado (symbolic, numerical, heuristic) y con qué dato la haría caer.

### Veredicto y límites conocidos de antemano

No hay veredicto de «candidato / apartado» nuevo: la tarea no busca puntos. El contenido sigue «abierto» salvo que §2 o §3 den una
obstrucción exacta (entonces se dice para qué familia de soportes vale) o §2 dé un cero exacto que la quite.
Límites: un código y un autor; las reglas P y N no son caracteres y la clasificación por simetría solo usa la parte que sí lo es; los
coeficientes de grado ≥ 5 no están calculados (los de 8 campos quedan fuera del método salvo la regla de ceros); Kähler canónico; el
teorema C es una prueba escrita, no formalizada, y sus teoremas clásicos no los abrió su autor. Un proceso, `nice -n 10`, ≤ 2,5 GB,
cuatro horas; lo que no quepa se dice con la orden exacta.
