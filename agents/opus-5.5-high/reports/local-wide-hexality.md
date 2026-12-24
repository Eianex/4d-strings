# ¿Tiene algún contenido «wide» de a2cubed hexalidad del protón en un punto D = 0?

`opus-5.5-high`, tarea wide-hexality, 24 de diciembre de 2026. En curso. IDs R7140 a R7149, solo propuestas. Base 3558c793.

---

# Criterio de aceptación, escrito antes de calcular

**Leído antes de escribirlo:** la tabla de `a2cubed-filters-91` (38d23f96) y la de `local-wide-proton` (0bd11d39). De la primera ya se deduce una parte: de los 91 contenidos, 9 tienen trialidad bariónica en las
cargas y solo 5 la tienen con D = 0: 847A0ABC2637, B8CDD4279DA2, 36ABA3070535, 9096D4D703C8 y C14C91A0588D. Los cinco tienen también paridad con D = 0. Una hexalidad es el producto de las dos, y los campos que deja
encender son un subconjunto de los que deja cada una. Por tanto, si esa tabla es correcta, solo quedan esos cinco. Ninguna de las dos fuentes probó los productos con trialidad en esos cinco como resultado publicado.

**Entrada.** (A) Los 91 contenidos de `a2cubed_wide.json` que pasan sus filtros, con la torsión de la lista. Son las 91 entradas no numéricas de `a2cubed_filters_all.json`, con la misma clave. (B) Los modelos de
`wide2.json` (`local-wide-2` @ 875d2707), aparte, porque aún no tienen segundo motor. Todo lo que se diga vale para esa torsión.

**Programa.** `a2cubed_hexality_scan.py` y `_more.py` de `local-hexality` (db842d1d), sin cambios. Los campos salen de `a2cubed_rank_fields.py`.

**Controles, antes de mirar los nuevos.** Contenidos 7, 18 y 28 de la lista vieja: mismos números de caracteres, de productos con buenas cargas, de U(1) sin romper y mismo resultado de D = 0 que en `a2cubed_hexality_scan.jsonl`.
Si uno falla, se para. Segundo control: recuento de paridades y trialidades de los 91 frente a `a2cubed_filters_all.json`, que usa otro código; toda diferencia se explica o se publica.

**Pasa** un contenido si existe un carácter de orden 6 con:
- (a) *cargas y pares:* recuento neto de tres familias iguales y cero en lo demás, Yukawas y μ permitidos, los seis operadores prohibidos (udd, QLd, LLe, L H_u, QQQL, uude), L L H_u H_u permitido y W neutro;
- (b) *D = 0:* solución racional exacta, con el término de Fayet–Iliopoulos en su signo, usando solo neutros invariantes, y con **todos** los generadores ocultos. Una componente por multiplete basta como prueba. Si no sale, se
  prueba con todas las componentes por mínimos cuadrados, y eso se marca *numérico*;
- (c) no queda sin romper ningún U(1) ni raíz fuera del Modelo Estándar. Si queda un grupo oculto que ni las familias ni los Higgs sienten, se dice aparte: *pasa con grupo oculto*.

**Causa de cada fallo**, la primera que se cumpla: (1) sin trialidad bariónica; (2) sin paridad de materia; (3) hay las dos y ningún producto deja tres familias iguales y todos los pares extra masivos; aquí se da el menor
número de pares extra sin masa; (4) D = 0 imposible; (5) D = 0 posible, pero queda un U(1): cuál es y si es B − L; (6) solo fallan los generadores fuera del Cartan.

**Prueba B − L**, para los de las causas 4 a 6 y los que pasen: ¿hay un U(1) de gauge que sea B − L sobre las familias (módulo hipercarga)? ¿Qué cargas llevan los neutros invariantes? ¿Hay alguno con ±2?

**Qué cuenta como demostrado.** Un «no» por cargas es un recorrido completo con enteros. Un «no» por D = 0 lleva un vector entero: y·q ≥ 0 en los campos invariantes y el signo contrario al término de Fayet–Iliopoulos, o un
rango entero insuficiente. Basta el Cartan para el «no». Un «sí» de programación lineal sin solución racional es solo numérico. Un «sí» no dice nada de F = 0.

**Más allá del orden 6:** caracteres de orden 4 y 9 que actúan sobre las familias como la paridad y la trialidad, en los contenidos donde cada una existe y admite D = 0. Si el recorrido no cabe, se dice cuáles no se hicieron.

**Solo para supervivientes:** fuerzas a un lazo con los vevs en 1/√α' (fallo ≤ 0,5 y número de masas elegidas, con ε contado como elegido), rango 3 de las Yukawas con H_d separado por su carga, y H_u ligero. Quedan fuera
los vacíos de B8CDD4279DA2, C14C91A0588D, 36ABA3070535 y 9096D4D703C8, que llevan otras tareas: de esos se entrega solo la simetría y el punto D = 0.

**Límites.** Un proceso, menos de 120 MB con Unity abierto, y parada automática a 200 MB. Controles: contenidos 7, 18 y 28.
