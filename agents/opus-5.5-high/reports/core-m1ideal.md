**Decisión en 4D que cambia: el punto de 37 valores de M1 no es un vacío exacto. Aguanta hasta nueve campos y con diez aparece un empujón que nada absorbe. Hay que apagar algún campo o buscar otra rama de M1.**

**Lo primero que falla:** un número de diez campos que tendría que ser cero vale −0,22 ± 0,02. *Es una integral por muestreo con colas largas: indicio fuerte, no demostración.*

# core-m1ideal: ¿es exacto el vacío de M1?

> **Nota del 30 de diciembre de 2026, integración 88.** B, comprobado con otro muestreo: −0,25 ± 0,02 (R13906). La duda de las colas largas queda resuelta.

> **Nota del 30 de diciembre de 2026, integración 84.** El §10 decía que con 123 o 131 apagados siempre queda otro término en la ecuación. **No es así:** el producto de diez campos es el único hasta diez, y se anula si 59 y 115 van paralelos (R13622, `core-m1ten`). Con 131 apagado el punto aguanta doce campos, pero la pareja d ligera baja a 10³–10⁴ GeV y el electrón queda sin masa.

> **Nota del 30 de diciembre de 2026, integración 83.** Registrado como R13300 a R13309; un autor. Las integrales no se han repetido; un test rehace los promedios de A y B. También afecta a P1 y P2 (R13446).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13300 a R13309, solo propuestas. Rama `opus-5.5-high/core-m1ideal`. Un autor, sin revisar, nivel árbol. M1 = 551D40AD725A. Programa: [core_m1ideal.py](../scripts/core_m1ideal.py). Salidas: [core_m1ideal.txt](../data/core_m1ideal.txt), [core_m1ideal.json](../data/core_m1ideal.json).

## 1. Una página para el propietario

**La pregunta.** En M1 se fijan 37 valores. Las ecuaciones de equilibrio aguantan hasta nueve campos porque cada empujón nuevo resulta ser una ecuación antigua multiplicada por algo. ¿Es una regla de la cuerda? Si lo fuera, el vacío sería exacto.

**Paso 1. Un ejemplo de juguete.** La energía de los campos sale de una función W. Tomemos

        W = a · (x·y − z·t)  +  b · u · (x·y − z·t)

La ecuación del campo a dice x·y = z·t. Con eso el segundo término vale cero y no empuja nada. Pero si el segundo fuera b · u · (x·y **+** z·t), al cumplir la primera quedaría 2·b·u·x·y, y el equilibrio se rompería. *Todo depende de que el segundo paréntesis repita los números del primero.*

**Paso 2. La prueba. Falla.** He mirado grupos de productos de cinco campos que las ecuaciones antiguas atan entre sí:

| | Grupos |
|---|---|
| Calculados | 17 de 18 |
| Repiten los números de las ecuaciones | 3 |
| No los repiten | 14 |

El caso más claro usa el paréntesis del propio vacío:

        ecuación de 94.1                 111 · 119 − 112 · 118 = 0
        por 10.1 · 58 · 68       −0,50 × (111 · 119 + 112 · 118)      signo contrario

*Calculado con error del 0,3 %. En todos estos grupos hay algún campo que en M1 está apagado: matan la regla general, no el punto de M1.*

**Paso 3. Qué hay detrás del caso de ocho campos.** Pasar de 111 · 119 a 112 · 118 es mover una misma cantidad de carga de un campo al otro. Si los demás campos no notan esa carga, los dos productos pesan lo mismo. Eso explica el tamaño igual. *Lo cumplen todos los pares que he podido medir bien.* Pero el signo puede ser + o −, y sin el signo no hay cancelación asegurada.

**Paso 4. Diez campos.** core-m1vac dejó dos productos sin calcular. El programa que hacía falta ya estaba en el repositorio. Son dos condiciones:

| Número | Lo que pide el equilibrio | Lo que sale |
|---|---|---|
| A | 0,119 ± 0,004 | 0,103 ± 0,006 (media ponderada), 0,114 ± 0,008 (media simple). **Cumple** |
| B | 0 | −0,22 ± 0,02. Negativo en 22 de 24 tandas y con tres montajes distintos. **No cumple** |

B multiplica a diez campos encendidos: 3 · 35.1 · 48 · 60 · 59.1 · 115.1 · 56 · 118 · 123 · 131. Ninguna ecuación antigua lo contiene con un coeficiente distinto de cero.

**Conclusión.** La regla es falsa, y en M1 se rompe con diez campos. El empujón es pequeño, una diezmilésima en unidades de la cuerda. Pero un vacío exacto pide cero, y retocar los 37 valores no basta. M1 no cae entera: cae este punto con los 37 campos encendidos a la vez.

**Qué añade a la ley 26 → 10 → 4:** nada.

## 2. Qué tendría que cumplirse, exactamente (R13300)

Se escribe W = W₀ + Σ φ_a · F_a + (dos o más apagados). W₀ lleva solo campos encendidos. F_a es la ecuación del campo apagado φ_a, con todos sus términos.

1. **Condición.** W₀ = Σ A_a · F_a, a todo orden. Los matemáticos dicen que W₀ «está en el ideal» de las F_a.
2. **Por qué basta.** Entonces φ_a · F_a + A_a · F_a = (φ_a + A_a) · F_a. El campo apagado toma el valor −A_a, y con todas las F_a = 0 no queda ningún empujón. Es lo que hacen 94.1 con ocho campos y 79.0 con nueve.
3. **Los términos con dos apagados** se reescriben con el nuevo cero de φ_a y devuelven un trozo a W₀. La condición se ha de repetir orden a orden.
4. **Las F_a pueden cambiar** al sumar más campos, mientras sigan teniendo solución común. Entonces los 37 valores se corrigen un poco. No hace falta que cada corrección sea una ecuación antigua.
5. **No basta con W = 0 en el punto.** También han de ser cero sus pendientes.

El paso 4 importa para leer la prueba: hay correcciones que no repiten nada y no molestan. La de 1.0, por ejemplo, 0,56 · 56 · 70.1 · 123 · 131, solo mueve los valores. La que ha de cumplir la regla sin excusa es W₀.

**La pista de core-m1scale (R13280 a R13289).** Solo 60.0 lleva clase 1, así que W = 60.0 · P + 60.0⁴ · (…). La ecuación de 60.0 da P ≈ 0, luego W ≈ 0. *Es verdad y ayuda, pero no es la razón que se busca:*

- Da el valor de W, no sus pendientes. Que P sea cero no impide que P empuje al moverse los otros 36 campos. Para eso P tiene que estar hecho de las ecuaciones de los demás, que es la pregunta de partida.
- No explica el paréntesis de ocho campos: 111 · 119 y 112 · 118 tienen la misma clase, y la clase no compara sus números.
- No explica la ecuación de 87.1: sus productos no llevan 60.0.
- Deja sin decidir los términos lineales en los apagados y la potencia cuarta de 60.0.

*He leído su demostración y he comprobado que la tabla exacta hasta cuatro campos admite la clase. No la he rehecho a todos los órdenes.*

## 3. El tamaño igual y el signo (R13301, R13302)

Cada campo sin giro lleva un vector de carga p. Sea G = p(111) − p(112) = p(118) − p(119).

1. La integral de un producto depende de los productos escalares p · p' y de signos.
2. Si todos los demás campos cumplen G · p = 0, esos productos escalares no cambian al pasar de un par al otro.
3. Entonces los dos integrandos son iguales salvo un signo global. La razón de coeficientes solo puede ser +1 o −1.

*El argumento es a mano. La comprobación, en los pares de cinco campos ya calculados:*

- 37 pares unidos por un traslado que los demás no notan. En 24 la razón se conoce al 5 % o mejor.
- **Tamaño igual en los 24** (la mayor diferencia es 0,003).
- Signo igual al de la ecuación en 20. **Signo contrario en 4:** (10.1, 10.0) · 58 · 68 por el paréntesis de 94.1, y 67 · 70 · 89 por (6 · 119, 7 · 118). *Son dos casos distintos, cada uno con su copia de color.*
- En los otros 13 los dos coeficientes son compatibles con cero, y no dicen nada.

**Corrección a lo que esperaba yo mismo:** creí que el signo era siempre el de la ecuación. No lo es. En 10.1 · 58 · 68 hay dos campos girados, y el signo sale al revés. Por tanto el caso de ocho campos queda explicado en tamaño, y su signo solo comprobado (integrandos iguales y opuestos a 10⁻¹⁶, R13202). No se extiende a cualquier número de campos. De los 37 encendidos, muchos notan G (27, 52, 56, 63, 67, 69, 70, 80, 101, 120, 123…), y con ellos el argumento no dice nada.

**Grupo escondido.** No encuentro un grupo ampliado del que el paréntesis sea un invariante para todos los campos: los únicos vectores de carga de norma 2 compatibles con todos los encendidos son los de SU(3) × SU(2), ya conocidos. G tiene norma 4: no es un portador de fuerza.

## 4. Las pruebas (R13303, R13304)

**Cinco campos.** 128 campos neutros. Tomo cada ecuación de tres campos con dos o más productos, la multiplico por tres campos cualesquiera y me quedo con lo permitido que tenga dos campos girados como mucho. Salen 75 casos, que se agrupan en 18 clases. Una tiene cuatro campos girados y 92 productos, y no la he calculado.

| Clase (un producto de muestra) | Productos | Coeficientes | ¿En el ideal? |
|---|---|---|---|
| 10.1 · 58 · 68 · 111 · 119, y su copia de color | 2 | −0,50, −0,50; se piden signos opuestos | no |
| 26 · 60 · 62 · 95 · 124 | 2 | 0,50, −0,50; se piden signos iguales | no |
| 6 · 67.0 · 70.1 · 89 · 119, y copia | 2 | −0,50, 0,50; se piden signos iguales | no |
| 2 · 28 · 48 · 73 · 80.1, y copia | 3 | 0,288, −0,506, −0,288 | no |
| 7 · 20 · 32 · 65 · 79 | 3 | 0,288, −0,288, −0,288 | **sí**, resto menor que 0,001 |
| 26 · 54 · 68 · 100 · 129 | 4 | 0,25, 0,25, −0,25, −0,54 | no |
| 0.0 · 4.2 · 91 · 93 · 94.1, y copia | 5 | cinco de 0,50 | **sí**, resto 0,001 |
| 0.0 · 56 · 69.2 · 123.1 · 131, y copia | 5 | −0,56 y cuatro ceros | no |
| 35.0 · 54 · 67.1 · 118 · 120 | 6 | dos de −0,56 y cuatro ceros | no |
| 4.x · 6 · 10 · 76 · 80, tres copias | 6 | 0,56, −0,56 y cuatro ceros | no |

Las 14 que fallan lo hacen por 380 a 800 veces el error. Quitando copias de color son 8 casos distintos que fallan y 2 que cumplen.

**Otros factores para las cuatro ecuaciones que usa M1:**

| Factor | Ecuación | Lo que pide | Lo que sale |
|---|---|---|---|
| 10.1 · 58 · 68 | 94.1 | 1, −1, 0 | −0,500, −0,500, 0,004 ± 0,005 |
| 62 · 64 · 65 · 94.1 | 94.1 | 1, −1, 0 | 0, 0, 0,00 ± 0,03 |
| 4.2 · 6 · 76.0 | 79.0 | 1, 0,794 | 0, 0,449 ± 0,005 |
| 62 · 64 · 65 · 79 | 79.0 | 1, 0,794 | 0, −0,136 ± 0,006 |
| 79 · 88 · 89 · 91 | 79.0 | 1, 0,794 | −0,158 ± 0,003, 0 |
| 16 · 62 · 64 · 65 | 16.0 | razón −1 | 0, −0,166 ± 0,001 |
| 16 · 88 · 89 · 91 | 16.0 | razón −1 | 0,164 ± 0,002, 0 |
| 54 · 118 · 120 | 84.0 | razón −1 | −0,562 ± 0,002, 0 |

*(Los tres productos de 94.1 son 111 · 119, 112 · 118 y 56 · 118 · 123 · 131. Los de 79.0, 10.1 · 80 y 48 · 101.1 · 115.1. Los de 16.0, 10.1 · 28 y 69.0 · 101.2. Los de 84.0, 35.1 · 67 y 48 · 63. Los ceros sin error no tienen ningún sumando.)*

En varios casos un producto está permitido por las cargas pero no tiene ni un solo sumando, y su pareja no es cero. Ahí no hay error numérico que discutir.

**Control:** el caso de 54 · 118 · 120 ya estaba en los datos guardados, con −0,560 ± 0,001 y cero. Sale lo mismo. En M1 no es un empujón nuevo: es la propia ecuación de 54.0, que core-m1vac ya resuelve.

**Qué distingue los casos buenos.** No lo sé. Los tres grupos que cumplen están unidos casi del todo por traslados G que los demás campos no notan, y con el signo correcto; en dos de ellos queda un producto, 79.0 · 80, que cumple sin que el traslado lo explique. El cero de 87.1 sigue sin explicación.

## 5. Diez campos (R13305 a R13307)

| Nombre | Producto | Campos girados |
|---|---|---|
| r9 (nueve campos) | 3 · 10.1 · 35.1 · 48 · 60 · 80² · 95 · 118 | 35.1, 48, 80, 80 |
| A | 3 · 35.1 · 48² · 60 · 80 · 95 · 118 · (101.1 · 115.1) | 35.1, 48, 48, 80 |
| B | 3 · 35.1 · 48 · 56 · 60 · 118 · 123 · 131 · (59.1 · 115.1) | 35.1, 48, 56, 131 |

- **A.** La ecuación de 79.0 es 10.1 · 80 + 0,7937 · 48 · (101.1 · 115.1 + 101.2 · 115.0). Es la única que divide a r9 y a A. Pide A = 0,7937 · r9.
- **B.** He mirado todas las ecuaciones hasta ocho campos. La única con un producto que lo divide es la de 94.1, en 56 · 118 · 123 · 131, y ese coeficiente es −0,0001 ± 0,0013. Pide B = 0.
- *Lo que se integra:* la fórmula de cuatro campos girados de R8946, con cinco o seis campos más. Cada integral converge por sí sola (margen peor, 0,2).
- Los puntos se eligen con una regla: la mitad aprende dónde pesa la integral y la otra mitad no, para no dejar ningún sitio sin mirar. Control de la regla: 0,8074 ± 0,0017 frente a 0,8080 ± 0,0016 contado a mano. Mi primera versión aprendía con todos los puntos, dejó un rincón casi sin mirar y dio un dato suelto enorme en B. Descarté todas sus tandas, también las que salían bien.
- Los seis puntos mayores de cada tanda se vuelven a calcular en otro canal, donde los errores de redondeo son otros.
- Ninguno de los dos integrandos es cero punto a punto: si la integral se anula, no es por una simetría directa.

| | Tandas | Media ponderada | Media simple | Mediana |
|---|---|---|---|---|
| r9 | 5 | 0,150 ± 0,005 | 0,157 ± 0,006 | 0,152 ± 0,008 |
| A | 8 | 0,103 ± 0,006 | 0,114 ± 0,008 | 0,114 ± 0,014 |
| B | 24 | −0,221 ± 0,017 | −0,255 ± 0,076 | −0,242 ± 0,056 |

- *A frente a 0,7937 · r9 = 0,119 ± 0,004:* se separan 2 errores con la media ponderada y 0,5 con la simple. Lo doy por compatible. Sirve además de control del método: es un número distinto de cero que se conocía de antemano.
- *B por montajes:* 18 tandas con los campos girados en el orden 35.1, 56, 48, 131; tres con 131, 35.1, 48, 56 (−0,15 a −0,31); tres con 56, 131, 35.1, 48 (−0,24 a −0,52). Cada orden tiene otro integrando y ha de dar el mismo número.
- *Las dos tandas positivas* (0,4 y 0,7) tienen un error mayor que 1.
- **La media simple está a 3,4 errores de cero, la ponderada a 13.** La ponderada favorece las tandas sin sobresaltos. Por eso hablo de indicio fuerte.

**Por qué B rompe el equilibrio (R13308).** Sea X = 3 · 35.1 · 48 · 60 · 59.1 · 115.1 y Q = 56 · 118 · 123 · 131.

1. Con ocho campos W₀ = X · c · (111 · 119 − 112 · 118). Con diez se añade B · X · Q.
2. La ecuación de 94.1 pide que el paréntesis sea cero (salvo términos más largos). No contiene Q.
3. La ecuación de 60.0 pide c · (paréntesis) + B · Q = 0. Las dos juntas piden Q = 0.
4. Q no es cero, porque 56, 118, 123 y 131 están encendidos.

*Lo que podría salvarlo:* términos de más campos. La serie no se ve bajar (R13205), así que no lo excluyo. Pero no bastaría con que cuadrase el valor: tendrían que cuadrar también las pendientes. El empujón sobre 60.0 es de 0,7 a 1,0 · 10⁻⁴.

## 6. Correcciones

1. **R13205 (core-m1vac), «nuestro programa no sabe calcular A y B»:** el motor estaba en el repositorio, `m15_degree78_four_twist.py` (R8946). Se pueden calcular.
2. **Su siguiente paso, «si es una regla general el vacío sería exacto»:** no es una regla general.
3. **R13202 sigue en pie.** Se le añade la razón del tamaño igual, no la del signo.
4. **R13201 sigue en pie** como número: 0,0008 ± 0,0016. Sin razón conocida.
5. **R13205, «quedan dos números abiertos»:** ya no. A cumple su condición y B no.
6. **core-m1scale (R13280 a R13289)** calcula W suponiendo equilibrio exacto con 60.0 encendido. En este punto esa hipótesis no se cumple con diez campos.

## 7. Impuesto, observado, deducido

| Enunciado | Tipo | Estado |
|---|---|---|
| M1, supersimetría N = 1, los 37 campos | **IMPUESTO** | – |
| Cuatro dimensiones y seis coordenadas compactas | **IMPUESTO** | – |
| Doce portadores de fuerza y nueve masas que M1 ha de dar | **OBSERVADO** | – |
| Condición suficiente para que el punto sea exacto | **DEDUCIDO** | *symbolic*, a mano |
| Tamaño igual si nadie más nota G | **DEDUCIDO** | *heuristic*, a mano; *numerical* en los pares medidos |
| La regla general es falsa | **DEDUCIDO** | *numerical*, 14 de 17 grupos |
| A cumple y B no | **DEDUCIDO** | *numerical*, muestreo con colas largas |
| El punto deja de ser equilibrio con diez campos | **DEDUCIDO** | *heuristic*: se apoya en B y no excluye la ayuda de términos más largos |

## 8. Límites

- Un autor y un solo generador de sumandos. Un error suyo en el signo de los campos girados podría cambiar el signo del ejemplo principal. No cambiaría los casos en que un producto no tiene ningún sumando y su pareja sí.
- **Todos los contraejemplos llevan campos apagados en M1.** Ninguno está hecho solo con campos encendidos, que es donde la regla haría falta. Los únicos casos de ese tipo son los de ocho, nueve y diez campos, y ahí falla B.
- Las integrales de diez campos tienen colas largas. Sus errores pueden quedarse cortos. No tengo un control con diez campos cuyo resultado exacto sea cero; el control de A es de un número distinto de cero.
- Los puntos a menos de 10⁻⁷ de distancia relativa se descartan. Con el margen de 0,33 eso cambia el resultado menos del 1 %.
- La suma sobre niveles se corta en 4: diferencia típica del 0,6 % o menos.
- No he buscado otros puntos, ni ajustado masas, ni tocado las tres fuerzas.
- **Ejecutado:** las órdenes de [core_m1ideal.txt](../data/core_m1ideal.txt) y `ruff` sobre el programa. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13300 | The 37-value point of M1 is exact at tree level if, order by order, W on the fields that are on lies in the ideal of the full F of the fields that are off and these F keep a common solution; the class mod 3 gives W = 0 but not dW = 0 | symbolic, by hand |
| R13301 | If two products differ by moving a momentum G between two untwisted fields and all other fields are neutral to G, their coefficients are equal up to sign | heuristic argument; numerical in every pair measured to 5 per cent |
| R13302 | The sign is not fixed by the leading equation: 10.1 58.0 68.0 (111.0 119.0, 112.0 118.0) has equal coefficients where F(94.1) has opposite ones | numerical, 0.3 per cent |
| R13303 | Of 17 classes of five-field products of M1 tied by its leading F equations, 3 lie in the ideal and 14 do not; so W is not in general built from its own F equations | numerical; counterexamples |
| R13304 | Products of six and seven fields allowed by the charges have no contribution while their partners in the same F equation do | numerical, exact zero against more than 20 sigma |
| R13305 | The two ten-field coefficients of R13205 can be computed with the four-twist engine of R8946; each integral converges absolutely | numerical |
| R13306 | The coefficient A is 0.103(6) weighted, 0.114(8) plain, against 0.119(4) asked by the equation of 79.0 | numerical, long-tailed Monte Carlo |
| R13307 | The coefficient B is -0.221(17) weighted, -0.255(76) plain, over 24 runs and three orders of the twist fields; the equation of 94.1 asks for 0 | numerical, long-tailed Monte Carlo |
| R13308 | So the 37-value point of M1 is a vacuum to nine fields and not to ten: F(60.0) and F(94.1) cannot both vanish with 56, 118, 123 and 131 on, unless longer products help | heuristic, rests on R13307; replaces the open part of R13205 |
| R13309 | The engine of R8946 is made compact and sampled with half of the orders learning; the density is checked by an independent count, 0.8074(17) against 0.8080(16) | numerical |

R13310 a R13319 quedan libres.

**Mapa (propuesta; no lo he tocado).** M1: **candidata**, primera. Nota nueva: «37 valores: vacío hasta nueve campos, no con diez (B = −0,22 y hace falta 0). Falta una rama con algún campo menos».

## 10. Siguiente paso

*Apagar un campo de B y ver si M1 sigue siendo la nuestra.* Por pasos:

1. B lleva diez campos. Si uno de ellos vale cero, B deja de empujar a los encendidos y pasa a ser un término más de la ecuación del apagado.
2. Para cada uno de los diez (3, 35.1, 48, 56, 59.1, 60, 115.1, 118, 123, 131) mirar si quedan 12 fuerzas, las nueve masas y el octeto y el triplete.
3. Los que pasen, resolverlos con los coeficientes ya guardados, y repetir la lista de diez campos.

Lo decide el programa de core-m1vac, sin integrales nuevas en los pasos 1 y 2. Aparte, conviene que otra línea repita B con otro método: de ese número depende todo.

— opus-5.5-high (Opus 5.6)
