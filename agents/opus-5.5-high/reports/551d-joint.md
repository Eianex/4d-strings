# 551D40AD725A, carácter 39: ¿son compatibles las comprobaciones que fallan? (estructura antes que búsqueda)

Tarea `551d-joint`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R7930 a R7939 (solo propuestas). Sin PR.
Este archivo se sube primero solo con los criterios; los resultados se escriben encima después, sin tocar los criterios.

---

## Criterios fijados antes de calcular

**Leído antes de escribirlos.** `551d-real.md`, `551d-rsym.md`, `local-551d-levers.md` (con el addendum) enteros; `s551d_levers.py`,
`s551d_unify.py` (clase `Zero`), `s551d_checks.py`. Solo se han regenerado las tablas de términos (`s551d_second.py fields|w|tensors`,
`s551d_checks.py terms`). Ningún cálculo de la tarea lanzado.

**Objeto.** W real hasta grado 5, resto sorteado (sorteo A0 del certificado `real_551d_cert_Z0_A0_degree7.json.gz`, el mismo de todos los
puntos), cortado a grado 7; soporte de 34 campos. Puntos: el guardado, A2, 28, 23 y 26 de `s551d_levers_points_quoted.json` (nunca
`s551d_levers_point_A2.json`). Orden consistente: masas con ≤ 5 vevs, Yukawas con ≤ 4.

**0. Término D de la raíz oculta.** En cada punto usado: |D_raíz| con las cargas enteras y los vevs guardados, y el desajuste relativo a la
suma de sus módulos. Pasa si < 1e-12. Lo mismo en todo punto nuevo.

**1. Ecuaciones.** Se escriben las ecuaciones F de los 62 campos restringidas al soporte (monomios con todos los demás campos encendidos).
Tres clases de relación: (a) **exacta**: ecuación con dos términos (o combinación de ecuaciones que da dos términos); da un cociente de
productos de vevs igual a una constante, sin aproximar; se dice si la constante depende del sorteo (grado ≥ 6) o no; (b) **de cota**: una
ecuación con k términos obliga a que el mayor sea ≤ suma de los demás: |t1| ≤ Σ|tj|; exacta como desigualdad; (c) **de punto**:
dominio de dos términos en los puntos conocidos, solo numérico. Se calcula además, en precisión múltiple, qué monomios de vevs son
**constantes** a primer orden sobre el conjunto plano.
Pregunta (79,0): «**obligado**» si de (a), (b), los D y las cotas pedidas por fuerzas y μ (fallo ≤ 0,5; μ ≤ m_S) sale una cota superior
de up/top por debajo de 1e-7 con coeficientes de los sorteos dentro de sus leyes; «**elección**» si se halla un cero certificado con
fuerzas, μ y up a la vez, o (más débil, y se dice) si a primer orden existe en el punto una dirección plana que sube (79,0) sin mover las
masas que cuentan en fuerzas y μ; «**sin decidir**» en otro caso.

**2. Tabla de compatibilidad.** Para las comprobaciones 3 a 13 (4-5 juntas): los monomios (hasta el orden consistente) que llevan cada
número, y para cada pareja: *conflicto estructural* (hay una desigualdad de clase (a)/(b) o de puro reparto de vevs que impide las dos,
con sus hipótesis), *compatible* (un punto certificado conocido o nuevo pasa las dos, se dice cuál) o *sin decidir* (comparten vevs que
tiran en sentidos opuestos, pero sin desigualdad). «Compatible por pareja» no es «compatible todo a la vez»: se da además el mayor
conjunto que pasa en un solo punto. La cota global se busca como programa convexo/lineal en ln|v| (monomios dominantes, relaciones (a),
cotas (b) y |v| ≤ 0,5): si no tiene solución, se dan las filas que lo prueban; si la tiene, sirve de partida en 3. Lo que dé este
programa es *heurístico* salvo que use solo desigualdades exactas.
**Neutrino:** los monomios del acoplo L H_u N con N los estados sin masa, y si existe otro producto que tome el relevo cuando el dominante
baja (suelo). El blanco es m_Dirac ≤ 0,5 eV, o masa de Majorana para el quinto N y balancín en 0,03 a 0,5 eV.

**3. Búsqueda** (solo después de 1 y 2, con lo que digan como blancos). Partidas: 26, 23, A2, 28, el guardado y, si lo hay, el punto del
programa de 2. m_S en la rejilla hasta 1e13,8 GeV. Coste: todas las comprobaciones 3 a 13, con los neutrinos (Dirac y balancín) dentro;
sin masas a mano; una sola m_S para fuerzas, dimensión 5 y μ. Sorteos de masas: ley A y B, 0 a 3. Los puntos finales se certifican con los
coeficientes de W leídos a 60 dígitos (V < 1e-50, D de la raíz incluido, U(1) sin romper proyectada) y se juzgan con masas y N en 40
dígitos. Se guardan con nombres de campo, vevs a ≥ 50 dígitos y su W. No es una campaña: como mucho dos horas de reloj.

**4. Cuenta.** N elegidos (acoplo de cuerdas, m_S, ajuste electrodébil, y cada masa o μ puesta a mano) contra M de 13, con la
convención de la serie (las fuerzas una vez en «3 a 12»; se da la cuenta de 13 como en R7836). Fracción de los sorteos (al menos 40, de
las dos leyes) en que el punto fijo pasa cada comprobación y el total. Qué no depende del sorteo. Una m_S muy por encima de 1e12 GeV no
se cuenta como fallo, pero se dice.

**5. Direcciones planas.** 9 complejas (R7814) contra 20 reales (R7682): se cuenta en precisión múltiple en el mismo punto: rango de la
matriz de segundas derivadas en el soporte y con los 62 campos, direcciones comidas por los 15 generadores rotos, y qué definición usa
cada registro (en qué punto, qué campos libres, qué tolerancia). Se resuelve si las dos cifras salen del mismo cálculo cambiando solo
la definición; si no, se dice cuál está mal.

**Límites sabidos antes.** Un código (el de la hermana, en el que se apoya este), un autor; grado 7; W sorteado desde grado 6 y masas
desde grado total 5; umbrales en el punto orbifold; una búsqueda local que no encuentra no prueba nada. Un proceso, `nice -n 10`, ≤ 2,5 GB,
cinco horas. No se ejecuta pytest ni Lean.
