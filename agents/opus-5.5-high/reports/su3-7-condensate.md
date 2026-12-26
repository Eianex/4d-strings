# SU(3)⁷: qué masas puede dar el SU(3) oculto

> **Nota de integración (26 de diciembre de 2026).** El motivo del punto 6 («un término cúbico solitario rompe 37 conjuntos») es flojo: con vevs pequeños puede compensarse con términos mayores. Los 47 conjuntos están recontados en `su3-7-nine.md` (R8023), que también resuelve los nueve abiertos.

Tarea `su3-7-condensate`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8000 a R8007 (solo propuestas). Sin PR. Un autor, nadie lo ha revisado.
Lectura CNcNNW y vacío exacto S = {A, B1, D2, E2} de `su3-7-vacuum.md`. Los criterios se subieron antes de calcular y están al final sin cambios.

## 1. Resultado

1. **El SU(3) oculto lleva un adjunto sin masa, P_Z, y b = 6.** Confirmado: es su única materia y ningún término le da masa a ningún grado. Lo primero permitido es P_Z⁴.
2. **¿Puede dar a los extra los 2·10¹⁵ GeV que piden las fuerzas? No, según el criterio fijado.** Hay dos casos:
   * **Vacío con la paridad de sector intacta: no, para ningún acoplo.** Tres parejas e y tres parejas de dobletes siguen sin masa. Son partículas cargadas sin masa, y las fuerzas fallan.
   * **Vacío con esa paridad rota por la propia dinámica: no en la zona calculable.** Con todas las masas en su máximo, el mejor desajuste es 2,0 en 1/α (se pedía 0,5), con α = 0,32.
     Si cada masa puede además ser menor que su máximo, las fuerzas encajan, pero solo con α ≥ 0,34 en la escala de la cuerda (acoplo de cuerda ≥ 2,9). Ahí ya no vale la teoría de perturbaciones
     con la que se construyó el modelo. No lo descarta, pero tampoco se puede calcular.
3. **Top: no.** Su Yukawa es como mucho del orden de (Λ/M)², unas 2·10⁻³ en el punto donde las fuerzas encajan mejor. Se necesitan unas 0,4.
4. **μ:** cero exacto si la paridad se mantiene. Si se rompe, hasta Λ⁴/M³, y habría que elegir a mano que sea pequeño. **La misma paridad que protege μ deja sin masa a las tres parejas e**: no se puede tener lo uno sin lo otro.
5. **Lectura conjugada (color ↔ anticolor): la lista no cambia.** Es el mismo grupo, con los mismos campos neutros y las mismas reglas.
6. **Top a partir de los singletes de familia F1 o F3, con F = 0 solo por reglas: no.** De los 187 conjuntos posibles, 47 dejan el grupo del Modelo Estándar. Uno es el vacío exacto, que no permite ese top. Los otros 46 sí
   lo permiten, pero en todos queda alguna ecuación F sin proteger. En 37 la rompe un término cúbico exacto que no puede anularse solo. **Quedan nueve abiertos**; el mejor tiene cinco ecuaciones sin proteger.

**Orden de preferencia:** el vacío exacto sirve como ejemplo resuelto, pero no como candidato a nuestro universo. El modelo SU(3)⁷ queda **en reserva**. Solo puede avanzar con un vacío en el que varios
términos se cancelen. La lista de sitios donde buscarlo es corta (nueve conjuntos) y en el primero, hasta grado 7, solo falta decidir un término de grado 4 (sección 10).

## 2. El sector oculto (R8000, R8001)

*Symbolic* (certificado de retículo, todo grado; `su3_7_hidden.py`) para lo permitido. La dinámica es *literature* más argumento físico.

* P_Zⁿ con campos de S está permitido solo para n = 4, 10… (n ≡ 4 módulo 6). A mano: la familia da n_B1 + n_E2 ≡ 0 módulo 3 y la regla 3 da n_P ≡ 1 módulo 3; el sector pide n par.
  El término más bajo es P_Z⁴E2³. (P_Z⁴A³ pasa las reglas de carga, pero lo anula la regla R4.)
* Es el contenido de SU(3) con N = 2 sin materia, más W = c u²/M, con u = tr P_Z² y v = tr P_Z³. Las superficies de Seiberg-Witten para SU(n) (hep-th/9411057, 9411048) dan las variables u, v y la escala Λ.
* **Clásicamente** quedaría una dirección plana: P_Z ∝ diag(1, ω, ω²), con u = 0 y v libre. Pero v·X·Sⁿ está permitido para los 28 neutros X de sector impar (C, P, F2; el más bajo es v F2 con un solo campo de S). Eso la levanta
  si los coeficientes no son cero. Por reglas no hay ninguna dirección con P_Z grande, porque los dos conjuntos con F = 0 por reglas permiten P_Z⁴.
* **Vacíos cuánticos** (*heuristic*): uno en u = v = 0, con dos fotones ocultos, que no rompe la simetría R y no da masa a nada; y tres con confinamiento, con u ~ Λ² y v = 0. Estos rompen la simetría R (r(u) = 2) y son
  los que se usan aquí. Los 28 neutros impares reciben ahí masa por u X X′.
* **Paridad rota:** W = u X²/M + X⁴/M tiene también ceros con X² ~ u, es decir X ~ Λ. X tiene r = 1 y sector impar, igual que P_Z. Que ese punto exista con D = 0 depende de coeficientes: se usa solo como el caso más favorable.
* **Sin estabilizar:** W ~ c Λ⁴/M depende del dilatón y de las cuatro direcciones planas, y una sola condensación las empuja. Aquí el acoplo es un dato libre; nada lo fija.

## 3. Orden de cada masa (R8002, symbolic lo permitido; el tamaño es una cota heuristic)

Cada masa es como mucho M (Λ/M)^p. El exponente sale de las reglas: r y la paridad de sector fijan p módulo 6. Los Goldstone se han quitado a mano: 2 e, 1 doblete y 1 octete. Una de las parejas de dobletes es el Higgs.

| parejas | paridad intacta | paridad rota |
|---|---|---|
| Q (1), u (1), triplete débil (1) | 2 | 2 |
| d (6) | 2 (cinco), 4 (una) | 2 (cinco), 3 (una) |
| e (6) | 2 (tres), **sin masa (tres)** | 1 (cinco), 2 (una) |
| dobletes (15 con el Higgs) | 2 (diez), 4 (dos), **sin masa (tres)** | 1 (seis), 2 (una), 3 (tres), 4 (cinco) |
| octetes (2) | 4 | 4 |
| Yukawa del top | 2 | 2 |

Los octetes son los peores: su término de masa tiene r = 0 y hay que esperar a u² (o al condensado de gauginos, que es del mismo orden).
Con la paridad intacta, el top solo une D1 con F1 y F3 con D3. Salen dos masas del mismo orden y una cero, que no se parecen a c/t = 0,004 sin ajustar.

## 4. Tamaños según el acoplo (R8003, heuristic)

El color, la fuerza débil y el SU(3) oculto tienen nivel 2, así que comparten el mismo acoplo α en la escala de la cuerda M = 5,27·10¹⁷·g_cuerda GeV, con g_cuerda² = 8πα. Entonces **Λ = M·exp(−2π/(6α))**.

| 1/α | g_cuerda | Λ (GeV) | orden 2, Λ²/M (GeV) | orden 4, Λ⁴/M³ (GeV) | orden 2 si fuera puro, b = 9 |
|---|---|---|---|---|---|
| 25 | 1,0 | 2·10⁶ | 1·10⁻⁵ | 2·10⁻²⁸ | 4·10² |
| 10 | 1,6 | 2·10¹³ | 7·10⁸ | 0,5 | 7·10¹¹ |
| 5 | 2,2 | 6·10¹⁵ | 3·10¹³ | 9·10⁸ | 1·10¹⁵ |
| 4 | 2,5 | 2·10¹⁶ | 3·10¹⁴ | 7·10¹⁰ | 5·10¹⁵ |
| 3 | 2,9 | 7·10¹⁶ | 3·10¹⁵ | 5·10¹² | 2·10¹⁶ |
| 2 | 3,5 | 2·10¹⁷ | 3·10¹⁶ | 4·10¹⁴ | 1·10¹⁷ |

**Para pasar de 2·10¹⁵ GeV** hace falta 1/α ≤ 3,16 en orden 2 y 1/α ≤ 1,66 en orden 4 (los octetes). Si los números de orden uno que no conocemos valieran 10, serían 4,2 y 2,2.
El paso de b = 9 a b = 6 es lo que más daño hace: con el acoplo habitual (1/α = 25) baja la masa de 400 GeV a 10⁻⁵ GeV.

## 5. ¿Se cierran las tres fuerzas? (R8004, heuristic: un lazo)

`su3_7_hidden_forces.py`. La cuenta es de ida y vuelta: extra más ligeros dan un acoplo mayor en M, y un acoplo mayor da una Λ mayor y extra más pesados. Se pide que las tres fuerzas medidas lleguen a M con el mismo α que se ha usado para Λ.

| caso | mejor desajuste en 1/α | dónde |
|---|---|---|
| paridad intacta, masas al máximo, compañeros a 1 TeV | 16 | 1/α = 1,4 |
| paridad intacta, masas libres por debajo del máximo, cualquier escala de compañeros ensayada | 2,0 (0,6 con factor 100) | borde, 1/α ≤ 0,9 |
| paridad rota, masas al máximo, compañeros a 1 TeV | **2,0** | 1/α = 3,16 |
| paridad rota, masas libres por debajo del máximo | encaja (≤ 0,5) | 1/α ≤ 2,9 (compañeros a 1 TeV), ≤ 3,8 (a 10¹⁰ GeV) |
| lo mismo con factor 10 en el máximo | encaja | 1/α ≤ 3,9 y ≤ 4,8 |
| paridad rota a 1/α = 5; 6; 8; 10 | 4,1; 7,6; 13,6; 18,5 | cualquier escala de compañeros ensayada |

* La línea «encaja» no es una predicción: usa una docena de masas libres para ajustar tres números.
* **Umbrales de la cuerda:** no están calculados para este modelo. Tendrían que aportar entre 2 y 18 en 1/α según la fila.
* Con α ≈ 0,3 y tantos estados, un lazo no es fiable. La respuesta sólida es la contraria: **para α ≤ 0,2 no hay solución** ni con todas las masas a su gusto por debajo del máximo (falla por 4 o más; con factor 10, por 1,3 o más; haría falta un factor 100).
* Si esta misma condensación rompiera la supersimetría, daría m₃/₂ ~ Λ⁴/(M·M_P²), hasta 10¹² GeV con 1/α = 3. Con compañeros a 10¹² GeV el mejor desajuste es 3,1.

## 6. La lectura conjugada y las otras (R8005, R8006)

* **Conjugada (cNCNNW), symbolic:** su contenido es el de CNcNNW con 3 y 3̄ cambiados. Los singletes de color y débil son los mismos, luego también los 64 neutros, las reglas y la lista de conjuntos planos. Es el mismo grupo dentro
  de SU(3)⁷; solo cambia a qué llamamos partícula. Todo lo anterior vale igual.
* **NWWNCN (niveles 2, 2, 10/3):** el mismo recorrido termina (1347 conjuntos, primos 2 y 3). Hay dos conjuntos con F = 0 por reglas y ninguno sirve: el grupo complejo que dejan tiene dimensión 20 y 26 (hace falta 12), y la órbita se va a cero. **Sin vacío exacto.**
* **NNNCNW en k_Y = 10/3:** el recorrido también termina (3130 conjuntos, primos 2 y 3). Hay un conjunto con F = 0 por reglas; el grupo complejo que deja tiene dimensión 14, no 12, y no se ha encontrado en él un punto D = 0. **Sin vacío exacto.**

En estas dos, a diferencia de CNcNNW, no se han recorrido los primos 5 o mayores.

## 7. Top con F1 o F3 (R8007)

*Symbolic* (retículo) más la lista finita de R7964. `su3_7_top_singlets.py top`.

* 187 conjuntos estables (el completo y los 186 de antes). Planos: S y S sin A. En S el único acoplo del top permitido es D1D3 con H_u de B2 o B3 (pesados); en S sin A, ninguno.
* 47 conjuntos dejan el grupo del Modelo Estándar en un punto genérico (*numerical*: rango del álgebra sin romper, 12). Son S y otros 46, y **los 46 permiten el top con F1 y F3**.
* En 37 de esos 46, alguna ecuación F lleva un único monomio del término cúbico exacto W₃. No se anula con otro del mismo grado; haría falta un término de grado mayor igual de grande.
* Quedan **nueve**. El mejor es A(1) B1(1) B2(2) B3(2) P1(1) D2(1) E2(2) F2(2) P2(2), 14 componentes. Tiene D = 0 con el grupo correcto (3·10⁻¹⁶, doble precisión, sin refinar), el top D1F1·B2·P2 y F3D3·B2·P2 a grado 4,
  y cinco ecuaciones F sin proteger, cuyos primeros términos son de grado 3, 4, 8, 9 y 11. La de grado 3 es B3 P2 + B3 P1 (más B2), con coeficientes conocidos, y se puede anular eligiendo una razón de vevs.
* Si no se pide el grupo del Modelo Estándar, sí hay conjuntos planos con ese top (por ejemplo P2 solo, con D1F1B2). Al menos 21 de los 26 acoplos posibles lo tienen; cinco se quedaron sin decidir en 60 s.
* **Qué implica:** un top grande y el grupo correcto a la vez necesitan que alguna ecuación F se cumpla por cancelación o porque un coeficiente permitido sea cero. Es lo contrario de lo que daba valor al vacío exacto.

## 8. Calculado, supuesto y límites

* **Calculado sin coeficientes:** qué potencia de P_Z permite cada masa, la lista de conjuntos y la lectura conjugada.
* **Supuesto:** vevs y coeficientes ≤ 1 en unidades de M (con 10 y 100 como variantes); que los vacíos con confinamiento se realizan; que P_Z y X cuentan una potencia de Λ. En la cuenta de Λ hay factores de orden uno (u = 6Λ² en la normalización
  habitual, dividido por g²) incluidos en el «factor 10».
* Los órdenes salen del emparejamiento más barato: es una cota superior del rango, no un valor. Las reglas 3 y 4 siguen siendo a mano (no en Lean).
* Un lazo, sin umbrales. No se ha usado el punto D = 0 numérico: nada de aquí depende de él.
* No se han corrido pytest ni Lean; solo los programas citados y `ruff`.
* **Literatura abierta (solo los resúmenes en arXiv):** hep-th/9407087 (Seiberg y Witten, SU(2) y confinamiento), 9411057 y 9411048 (SU(n)), 9505062 (puntos especiales de SU(3)). La cuenta de vacíos con W = u² es un argumento mío sobre esas superficies, no está copiada de ahí.

## 9. Títulos propuestos para el registro

* **R8000** (symbolic): *Exact vacuum of the SU(3)^7 model: the only matter of the hidden SU(3) is one chiral adjoint P_Z; P_Z^n is allowed in W only for n = 4 mod 6, so it is massless to every degree and b = 6.*
* **R8001** (heuristic): *Its hidden sector is N = 2 SU(3) without matter deformed by u^2; the vacua that break the R symmetry have u ~ Lambda^2, and one at u = v = 0 keeps it.*
* **R8002** (symbolic for the powers): *Masses from it scale as Lambda^2/M (Q, u, five d, triplet), Lambda^4/M^3 (both octets); with the sector parity kept three e and three doublet pairs stay massless, and mu = 0 is tied to the massless e pairs.*
* **R8003** (heuristic): *With b = 6 and level 2 the order-2 masses exceed 2e15 GeV only for 1/alpha <= 3.2 at the string scale, the octets only for 1/alpha <= 1.7; at 1/alpha = 25 they are 1e-5 GeV.*
* **R8004** (heuristic): *No self-consistent one-loop unification for alpha <= 0.2 even with all masses free below their maxima; with masses at their maxima the best miss is 2.0 in 1/alpha; the top Yukawa is at most about (Lambda/M)^2.*
* **R8005** (symbolic): *The colour-conjugate reading cNCNNW has the same neutral scalars and rules, hence the same list of vacua.*
* **R8006** (numerical): *In the readings NWWNCN and NNNCNW (k_Y = 10/3) no set of fields with F = 0 by selection rules leaves the Standard Model group (primes 2 and 3 followed).*
* **R8007** (symbolic): *Of the 187 stable sets of the reading CNcNNW, 47 leave the Standard Model group; 46 of them allow a top with the family singlets F1 or F3, and none of these has F = 0 by selection rules; in 37 a lone exact cubic term breaks it, nine stay open.*

Nota propuesta para R7965: «romper solo la simetría R» permite esas masas, pero con tamaños distintos (Λ²/M y Λ⁴/M³).

## 10. Siguiente paso exacto

Pregunta finita, si se quiere seguir con este modelo: en el conjunto de 14 componentes de la sección 7, **¿se anula la ecuación F de grado 4, la que sale del término B2 P1 D2 F2?** Es el único término sin decidir de grado menor que 8. Primero se
construye su invariante con tensores (`su3_7_w.py`) y se mira si es cero sobre ese conjunto; si no lo es, hace falta su coeficiente. Si se anula, el conjunto es un vacío con top hasta grado 7 y se pueden leer sus masas.
Si no, se pasa a los otros ocho de la lista, que está en `data/su3_7_top_singlets.txt`. No hacen falta sorteos.

Para repetir (desde la carpeta de programas, `PYTHONPATH=../../../src:.`): `su3_7_hidden.py`; `su3_7_hidden_forces.py`; `su3_7_top_singlets.py conj`, `top` (cinco minutos; `top short`, medio), `others 3`, `others 13 3000`.

---

## Criterios (fijados antes de calcular)

Leído antes: `RULES.md`, los informes `su3-7-vacuum.md` y `su3-7-breaking.md`, los programas `su3_7_rules/lattice/exact/unique` y #857. Nada
ejecutado. A mano he visto: con r(W) = 1 (módulo 3), P_Z tiene r = 1 y sector impar, así que P_Z² está prohibido y P_Z⁴ parece permitido.

1. **Contenido oculto.** Con código: ¿están permitidos P_Z², P_Z³, P_Z⁴ por neutros del vacío S = {A, B1, D2, E2}? ¿Algún otro campo lleva carga de Z?
   Se trata el caso que salga (SU(3) con un adjunto: b = 6), no el SU(3) puro. El SU(3) puro (b = 9) se da solo como comparación.
2. **Cota de masas.** Para cada pareja extra, el doblete de Higgs y el top: el primer operador que deja la dinámica (tr P_Z², tr P_Z³, W^αW_α y potencias),
   por retículo, a todo grado. Tamaño máximo: escala de corte = escala de la cuerda, coeficientes ≤ 1, vevs ≤ 1. Es una cota *heuristic*, no una masa.
3. **Sí / no.** Sí = existe un acoplo de cuerda para el que, con los extra a la masa máxima que les toca, las tres fuerzas medidas llegan sin divergir a la
   escala de la cuerda con el acoplo común (niveles 2, 2, 10/3; desajuste ≤ 0,5 en 1/α, el umbral de siempre) y la Λ que usa es la de ese mismo acoplo. No = no
   existe para ningún acoplo con α ≤ 1. Correcciones de umbral: si no están calculadas, se da el tamaño que harían falta.
4. **Lectura conjugada.** ¿Cambia el conjunto de escalares neutros o las reglas? Si no cambia, la lista es la misma, y se comprueba con código. Otras
   lecturas con niveles (2, 2, 10/3), solo si el mismo programa las admite en menos de una hora.
5. **Top de F1 o F3.** Sí = conjunto de campos con F = 0 por reglas, D = 0, grupo del Modelo Estándar y el término permitido. No = la lista finita no lo tiene.
   Una respuesta «no» vale solo para «F = 0 por reglas»: no dice nada de cancelaciones entre coeficientes.
6. Cada respuesta es un orden de preferencia para este modelo, no una sentencia. Sin sorteos. Tres horas, un proceso.
