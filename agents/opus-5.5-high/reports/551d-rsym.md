# 551D40AD725A, carácter 39: soportes con simetría R exacta (ceros de F a todo orden)

Tarea `551d-rsym`, `opus-5.5-high` (Fable 5.2), 26 de diciembre de 2026. IDs propuestos R7900 a R7909 (solo propuestas). Sin PR.
Este archivo se sube primero solo con los criterios; los resultados se escriben encima después, sin tocar los criterios.

---

## Criterios fijados antes de calcular

**Leído antes de escribirlos (abierto, no de memoria).** `reports/551d-real.md` y `reports/551d-structure.md` enteros (rama
`opus-5.5-high/551d-real` @ d30f8c98); `structure_551d.py` (`load`, `Masses`, `cone`, `Rules`, `echelon`, `member`, `rsym`, `orders`);
las cabeceras de `real_551d.py` y `real_551d_mp.py`; `data/structure_551d_rsym.json` (solo la forma y las dos filas que conservan todas
las parejas: semillas 243 y 320, con 19 y 16 campos apagados cuya ecuación F no está vacía por G, S, H, P); de la hermana, solo lectura:
`reports/local-551d-unify.md` (@ 9b446461) y `reports/local-real-w.md` (@ 2c7a1b60); el tablón #857. No se ha lanzado ningún cálculo.

**Objeto.** Contenido 551D40AD725A, carácter 39, los 62 campos sin carga del Modelo Estándar de la tabla de `551d-climb`
(`/tmp/551d-real/X.pkl`, cuentas de W 16, 13, 10, 51, 107, 269, 608, 2780 de grado 3 a 10; se comprueban). Las reglas: G (gauge), S, H, P
en la forma de programa entero de `structure_551d.Rules` (matriz A, lado derecho b para un término de W); N, I y la regla de ceros
(sumas de niveles e imágenes) solo quitan monomios, nunca añaden.

### 0. Definiciones y lo que hay que demostrar

- **Etiqueta** de un campo j: su columna l_j de A (enteros). M = red de las columnas auxiliares. L(S) = red generada por M y las l_j de
  los campos encendidos S. w = b (etiqueta de W). Un monomio de W con exponentes n cumple Σ n_j l_j ∈ w + M (condición necesaria).
- **Soporte R débil** (lo que buscó `rsym`): w ∉ L(S). Ningún monomio de W está entero encendido. No basta para F = 0.
- **Soporte R fuerte:** w ∉ L(S) **y** w − l_j ∉ L(S) para todo campo j apagado. Entonces todo monomio de W tiene grado total ≥ 2 en
  campos apagados, luego ∂W/∂φ = 0 para todo campo en todo punto del soporte y a todo orden, sin sorteo y con cualquier coeficiente.
  Aritmética entera exacta (`echelon`, `member`).
- **Lema que se usa (se escribe la prueba en el informe):** todo subconjunto de un soporte fuerte es fuerte. Por eso la lista completa es
  la de los soportes fuertes **maximales**, y se enumeran por vuelta atrás (incluir/excluir con poda exacta).
- **Control de las reglas:** todos los monomios de W de la tabla (grado 3 a 10) tienen que cumplir Σ n l − w ∈ M; si alguno no, la forma de
  red de las reglas está mal y se dice antes que nada. Lo mismo para las entradas de los tensores de masas con el w correspondiente.
- **Prueba más fina (holomorfía):** un soporte que no es fuerte por la red puede tener igualmente todas las ecuaciones vacías porque los
  exponentes tienen que ser ≥ 0. Para cada campo apagado j: (i) programa lineal real (n ≥ 0, auxiliares de la regla H y P ≥ 0): si no tiene
  solución, la ecuación está vacía a todo orden (certificado de Farkas); (ii) si lo tiene, programa entero con exponentes ≤ 40: «vacía
  hasta exponente 40» no se escribe como «a todo orden». (iii) Además se cuenta qué monomios **de la tabla** (W real, grado ≤ 10, los 76
  ceros fuera) son lineales en j con el resto encendido, y su coeficiente si es exacto (grado 3, 4) o calculado (grado 5).

### 1. Los dos soportes (semillas 243 y 320) y la lista

Para cada uno: (a) fuerte por la red, sí o no; (b) la lista de campos apagados con ecuación no vacía, con el número mínimo de vevs y si
el monomio mínimo está en la tabla y con qué coeficiente; (c) **refutado** si hay al menos un monomio de la tabla de grado ≤ 5 con
coeficiente conocido no nulo lineal en un campo apagado y con el resto encendido (entonces F ≠ 0 en el punto genérico del soporte);
**demostrado** si es fuerte, o si todas las ecuaciones están vacías por (i); **sin decidir** en otro caso (se dice qué falta).
(d) Si queda refutado: cascada exacta. Una ecuación de un solo término (hasta el grado comprobado) obliga a apagar uno de sus campos;
se sigue cada rama (profundidad ≤ 6) hasta un subsoporte sin ecuaciones de la tabla, y se le aplican (a) a (c) y el cono D.
**Lista completa:** todos los soportes fuertes maximales de los 62 campos. Si la vuelta atrás termina, la lista es completa (se dice el
número de nodos); si no termina en 60 minutos, se da lo hallado, el número de ramas abiertas y se dice «parcial». Para cada soporte
fuerte maximal: tamaño, rango de las cargas, cono D, U(1) sin romper y campos del Modelo Estándar cargados bajo ellas.

### 2. Términos D y grupo que queda

Cono D exacto: programa lineal con las cargas enteras y el vector de Fayet-Iliopoulos de la tabla (el mismo de `cone`, con |v|² ≤ 0,36 y
también sin cota), y después solución racional exacta comprobada (fracciones). Como un subconjunto de un fuerte es fuerte, la pregunta es
si **dentro** de cada fuerte maximal hay un punto D-plano: basta el cono del maximal entero con v ≥ 0 (campos a cero permitidos). Se da:
campos obligados a cero por D (programa lineal por campo), el soporte efectivo, direcciones planas complejas (campos − rango), el rango
de las cargas (14 = todo roto; la raíz oculta rota si un doblete suyo tiene vev), y para cada U(1) sin romper la lista de estados con
carga del Modelo Estándar que la llevan. **Excluido** si una U(1) sin romper tiene estados quirales del Modelo Estándar cargados de modo
que no es la hipercarga (se dice cuáles); una U(1) oculta que solo llevan singletes o parejas se anota (deja N sin masa), no excluye.

### 3. Masas (solo en soportes que pasan 1 y 2)

Orden consistente y W real hasta grado 5 como en `551d-real` (variante Z0; resto sorteado, leyes A y B, sorteo A0 y semillas 2001, 3001).
En un soporte fuerte el punto no depende de W: no hay descenso de F, solo D = 0; el punto se elige en el conjunto D-plano (los módulos
elegidos se cuentan como direcciones planas usadas, aparte). Antes de cualquier número: **cota sin sorteo** del rango de cada bloque de
parejas (Q, d impar, d par, Higgs, L, e, W3, octete) con los términos de la tabla (≤ 8 vevs) y a todo orden (patrón del programa entero),
y el número mínimo de vevs con que entra cada pareja. Si una pareja solo toma masa con más de 8 vevs (fuera de la tabla), su masa se
estima como coeficiente de orden uno por el producto de vevs del monomio mínimo y se marca «fuera de la tabla, estimación»: no cuenta
como reproducida ni como fallo calculado. Con lo que sí está en la tabla: `real_551d_mp.py checks` (multiprecisión, umbral de «sin masa»
1e-40 relativo como en `551d-real`), 20 sorteos por ley en multiprecisión, las trece comprobaciones sin cambio, μ, top, W3/octete con
el coeficiente calculado −7,040 ± 0,031 (iguales), neutrinos (Dirac o Majorana y valor), electrón. Cuenta «N elegidos contra M de 13»
y tabla de qué no depende del sorteo. Si ningún soporte pasa 1 y 2, esta sección se limita a las cotas sin sorteo.

### 4. Si ninguno sirve

Se dice qué condición falla en cada soporte (ecuación F no vacía, cono D, U(1) con campos del Modelo Estándar, pareja sin masa a todo
orden) y se examina sin búsqueda nueva el tercer tipo: soporte fuerte S más **un** campo φ encendido con vev pequeño ε que rompe la
simetría. Para cada fuerte maximal con cono D y cada campo φ apagado: orden mínimo (programa entero) con que aparece un término en
alguna ecuación F al encender φ, es decir la potencia de ε y de los demás vevs de la primera violación; y qué parejas ganan masa. Es una
tabla de órdenes, no una búsqueda de ceros.

### 5. Guardado

Soportes y puntos certificados en `.json.gz` con nombres de campo, vevs y coeficientes en texto de ≥ 50 dígitos, en el formato de
`real_551d_mp.cert` (el que lee `s551d_unify.py`); para un soporte fuerte el certificado lleva además la prueba (los caracteres o la
forma escalonada que excluyen w y w − l_j).

### Veredicto y límites conocidos de antemano

*Candidato*: un soporte demostrado (F = 0 a todo orden), D-plano, sin U(1) excluyente, que pasa las 13 en ≥ 5 % de los sorteos con las
dos leyes. *Abierto*: existe soporte demostrado y D-plano pero falla alguna comprobación no experimental, o no hay soporte demostrado y
nada lo excluye. *Apartado*: solo con fallo experimental o matemático demostrado. «No encontrado» no es «imposible».
Límites: las reglas G, S, H, P en forma de red son condición necesaria de los monomios (se comprueba contra la tabla hasta grado 10, no
más allá); la tabla y sus tensores llegan a grado 10 y 8 vevs; coeficientes de grado ≥ 6 sorteados; Kähler canónico; correcciones no
perturbativas a W no consideradas; un código y un autor. Un proceso, `nice -n 10`, ≤ 2,5 GB; cinco horas.
