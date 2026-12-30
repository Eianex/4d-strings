**Decisión en 4D que cambia: M1 puede ir por delante de M56 en el mapa, pero con otro enunciado. El punto de 37 valores es un vacío solo hasta cuatro campos. Con los productos de seis campos deja de serlo, y se arregla encendiendo un valor más, el 124.0. Veredicto: confirmado con cambios.**

**Lo primero que falla:** la ecuación F del campo 87.1. Parece tener varios productos, pero al usar las otras ecuaciones se queda en uno solo, y uno solo no se puede cancelar.

# core-review1: revisión de core-fair1 (M1 frente a M56)

> **Nota del 30 de diciembre de 2026, integración 84.** Las 22 direcciones reales libres del punto de M1 son por donde puede caer en el orden siguiente (R13501). Contando todos los productos permitidos, los conjuntos sin ecuación de un término son 6791 (R13503).

> **Nota del 30 de diciembre de 2026, integración 81.** **RESUELTO** (`core-m1vac`, R13200 a R13204): los tres coeficientes están calculados y se cancelan (0,0008 ± 0,0016). Los 37 valores no quedan excluidos, 124.0 no hace falta y el punto llega a ocho campos encendiendo un poco el 94.1. **CORRECCIÓN al apartado 5** (R13282): en un equilibrio exacto W cae a unos 10⁻⁹, y no hace falta un segundo número pequeño puesto a mano.

> **Nota del 30 de diciembre de 2026, integración 80.** Registrado como R13040 a R13052. Es otro agente de la misma línea y modelo, con programa propio: no es una revisión de fuera. Al integrar se ha repetido lo que dice cada registro. M1 pasa a primera candidata y M56 a segunda, de forma provisional: `core-m1vac`, en marcha, calcula los coeficientes que deciden.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13040 a R13052, solo propuestas. Rama `opus-5.5-high/core-review1`. Revisa `core-fair1` @ 8825d316. Mismo identificador de modelo que el autor revisado: es otro programa, no otro modelo. M1 = 551D40AD725A.

## 1. Una página para el propietario

**La pregunta.** core-fair1 dice que M1 tiene un punto donde todo encaja menos las tres fuerzas, y que por eso adelanta a M56. He rehecho las cuentas con un programa propio, buscando el error.

**Paso 1. Lo que aguanta.** Las ecuaciones D y F se cumplen hasta cuatro campos. Quedan exactamente nuestras 12 fuerzas: de 34 generadores se rompen 22, y entre el último roto y el primero intacto hay un salto de 0,09 a 10⁻¹⁶. No queda B − L ni otra fuerza sobre la materia. No hay medias cargas.

**Paso 2. Lo que no aguanta.** Tres ecuaciones, leídas en orden:

        ecuación de 16.0     69 · 101      =  10.1 · 28
        ecuación de 79.0     48 · 101 · 115 =  −0,503 · 10.1 · 80
        ecuación de 87.1     cinco productos de seis y siete campos

Al meter las dos primeras en la tercera, sus cinco productos se vuelven el mismo:

        (un número) · 10.1 · 28 · 48 · 80 · 118 = 0

Los cinco valores están encendidos. Solo se cumple si ese número es cero por casualidad.

**Paso 3. Tiene arreglo.** El campo 124.0 se une con 87.1 y puede compensarlo. Es justo el que core-fair1 apagó. Con él encendido, muy pequeño (de 0,015 a 0,022), hay solución hasta siete campos en los tres sorteos, y siguen quedando 12 fuerzas. *El punto bueno tiene 38 valores, no 37.*

**Paso 4. La escalera de masas no era 0, 3, 7.** Core-fair1 contó el Higgs ligero con una entrada que el propio ajuste anula. Contando bien:

| Higgs que se deja ligero | quarks up | quarks down | leptones |
|---|---|---|---|
| 51 con 53.0 (el del top) | 0, 9, 10 o más | 2, 6, 14 | 4, 9, 15 |
| 14 con 39.1 | 2, 2, 3 | 2, 8, 11 | 5, 7, 12 |

Las nueve masas siguen sin ser cero. Pero «la escalera sale sola» no se sostiene.

**Paso 5. De qué dependen las masas.** De 366 productos hasta siete valores, 249 no los decide ninguna regla. Si todos valieran cero, solo tendrían masa un quark up y uno down. *Los tres leptones dependen por entero de ellos.* No es lo probable: apagando al azar uno de cada cuatro, las nueve masas sobreviven 12 veces de 12.

**Conclusión.** M1 queda **por delante** de M56, por menos de lo dicho y de forma provisional. La sostienen tres cosas comprobadas: solo 12 fuerzas, cargas enteras y un fallo menor en las tres fuerzas (2 frente a 4, y se admite 0,5: fallan las dos). **Qué añade a la ley 26 → 10 → 4:** nada.

## 2. Punto por punto

| | Punto | Veredicto | Lo que sale en mi programa |
|---|---|---|---|
| 1 | D = 0, grupo entero | **confirmado** | 22 cargas: 2·10⁻⁴⁰; 16 raíces: 3·10⁻⁴¹; término de Fayet-Iliopoulos 0,025 |
| 2a | F = 0 hasta cuatro campos | **confirmado** | las mismas 10 ecuaciones entre los 272 estados; F ÷ suma de módulos ≤ 1,4·10⁻¹⁷; todas de campos apagados |
| 2b | No falta ninguna | **confirmado** | 301 de 301 productos neutros permitidos están en la tabla, ninguno prohibido de más |
| 2c | «Ninguna ecuación con un solo término hasta ocho» | **cae como argumento** | es cierto producto a producto, pero la de 87.1 se reduce a uno solo con seis campos |
| 3 | Exactamente 12 fuerzas | **confirmado** | rango exacto 14 + 8 raíces = 22; cargas sobre la materia aparte de la hipercarga: 0; cargas eléctricas enteras en los 272 estados |
| 4 | Nueve masas, mezcla, tres neutrinos | **confirmado con cambios** | ninguna es cero; órdenes corregidos; todo descansa en productos sin decidir |
| 5 | Un número ajustado | **confirmado para el Higgs** | un determinante complejo de un bloque 3 × 3; el valor de W es un segundo número pequeño que no se había contado |
| 6 | M1 por delante de M56 | **confirmado con cambios** | delante, por menos; véase el apartado 6 |

## 3. El vacío más allá de cuatro campos (R13042 a R13044)

Los productos de cinco a ocho campos no son pequeños en este punto. Cada campo de más multiplica por 2,5 · valor, y ese factor llega a 1,27. En la ecuación de 7.0, por ejemplo, los exactos suman 8·10⁻³ y los de ocho campos 4·10⁻² *(tamaños sorteados)*. Cortar en cuatro no es una aproximación controlada.

He vuelto a resolver el punto con esos productos dentro, quitando antes los 9 ceros exactos que ve la regla (de 89). De uno a tres sorteos en cada caso:

| Productos hasta | con los 37 valores | con 124.0 encendido |
|---|---|---|
| 5 campos | resuelto, 3 de 3 | no probado |
| 6 campos | **no**: 10.1 se va a cero (1 sorteo) | resuelto, 3 de 3 |
| 7 campos | **no**: igual (1 sorteo) | resuelto, 3 de 3 |
| 8 campos | no, 3 de 3 | no, 2 de 2 |

- En los casos resueltos los tamaños cambian por un factor de 0,36 a 1,8, y se siguen rompiendo 22 generadores.
- **El argumento de 87.1** usa las ecuaciones exactas de 16.0 y 79.0. El número que tendría que ser cero es α − β − γ ÷ 1,99, con tres coeficientes de seis y siete campos que nadie ha calculado. Si una regla desconocida lo anulara, los 37 valores bastarían.
- **Con ocho campos** aparecen las primeras ecuaciones de los campos encendidos: 25 en total, 12 de ellos. No encuentro solución desde este punto, pero solo he probado con esos campos encendidos. **Queda abierto**, no refutado.
- **Direcciones libres:** dentro de los 37 valores son **22** reales, no 16. De los 22 generadores rotos solo 16 dejan el punto dentro de los 37 campos.

## 4. Masas (R13045 a R13048)

**La lista.** Mis reglas dan los mismos 366 productos hasta siete valores, y la regla general de ceros del repositorio repite los 11 ceros y los 249 sin decidir. He extendido la lista a once valores.

**Los órdenes.** Los he medido sin emparejar nada: hago todos los valores más pequeños a la vez y miro cómo baja cada masa, con 90 cifras. Las parejas de más coinciden (d: 1, 1, 2, 2, 2, 4, 9, 14). Las familias ligeras no. *Por qué:* el bloque del Higgs lleva 14–39.1 (cuatro valores) y 51–53.0 (cinco). Para tener un Higgs ligero hay que anular su determinante, o sea, quitar una de esas entradas. El programa de core-fair1 calcula la mezcla de 14 y 51 con la entrada todavía puesta.

**Lo que muere si los 249 fueran cero:**

| | con todos | sin los no decididos |
|---|---|---|
| up | 3 masas | 1 |
| down | 3 | 1 |
| leptones | 3 | **0** |
| parejas d de más | 8 de 8 | 6 de 8 |
| parejas L de más | 3 de 3 | 1 de 3 |
| octeto y triplete | sí | sí |

«No decidido» no quiere decir sospechoso: son productos con más de dos campos girados, donde la regla no entra. En la tabla exacta, 18 de los 24 coeficientes de ese tipo con cuatro campos no son cero.

**Los tamaños** *(heurístico, sorteos)*: la segunda familia up sale de 0,04 a 0,42 de la primera. La segunda down cambia de 7·10⁻⁵ a 9·10⁻² al pasar la lista de siete a once valores, así que la suma no está asentada. En cinco de seis sorteos el compañero principal del top no es el quark down más pesado: se junta sobre todo con el más ligero (mezcla de 0,99; en la naturaleza, 0,009).

**Neutrinos.** 66 campos impares, dos absorbidos, 64 con masa a los nueve valores. Quedan tres neutrinos ligeros; el mayor, 4·10⁻² eV en mi sorteo y 4·10⁻³ en el suyo. Es solo un tamaño.

## 5. Elegidos y reproducidos (R13049)

| Elegido a mano | Cuántos |
|---|---|
| La cuerda y qué campos se encienden (uno añadido) | decisiones discretas |
| Tamaños y fases | 22 direcciones reales |
| Higgs ligero | 1 número complejo |
| m_S y masa de los gauginos | 2 |
| **Medidas reproducidas sin elegir** | **ninguna** |

**Un segundo número pequeño que no se había contado.** Al romper la simetría de orden 3, W ya no es cero por simetría. Es cero hasta siete campos, y con ocho hay cuatro productos permitidos con todos los campos encendidos. Con el tamaño de los sorteos, W ≈ 2·10⁻³ y la masa del gravitino sería de unos 8·10¹⁴ GeV, muy por encima de los 10⁷ a 5·10⁹ supuestos. Haría falta W ≤ 10⁻⁸. *Es una estimación; en M56 no se ha mirado.*

## 6. La misma vara para M56

*Es justo comparar* lo que no depende de buscar: las cargas enteras (M56 tiene medias cargas sueltas), las fuerzas que quedan en cada punto (12 frente a 41, aunque las de más de M56 no tocan la materia) y las tres fuerzas con las masas de cada punto. *No es justo comparar* lo que mejora buscando: M1 pasó por 7950 casos y M56 no, así que M56 puede tener un punto mejor. Tampoco sirven ya tres filas de la tabla. La de la primera ecuación rota da ahora seis campos en M1 (arreglable) y siete en M56, donde nadie ha combinado ecuaciones. Las de charm entre top y neutrinos comparan sorteos. En el protón lento M56 va mejor. M56 no se ha rehecho aquí.

**¿M1 por delante, a la par o por detrás de M56? Por delante, de forma provisional.**

## 7. Correcciones a `core-fair1`

1. **R12905, R12907:** añadir «hasta cuatro campos; con seis, la ecuación de 87.1 obliga a encender también 124.0».
2. **R12908 y el paso 5:** los órdenes 0, 3, 7 / 2, 6, 11 / 4, 7, 10 se cambian por los del apartado 1. La frase «la escalera sale sola» se retira.
3. **16 direcciones libres → 22.**
4. **Los campos 17.0 y 18.0 sí están en la tabla exacta.** Son combinaciones de seis estados que comparten etiquetas con el octeto y el triplete: (23 − 29 + 36) ÷ √3, (37 − 38) ÷ √2 y 271 (la tercera, 19.0). Los conjuntos que se dejaron fuera por eso se pueden calcular.
5. **«Un número ajustado»:** uno para el Higgs; el tamaño de W es otra condición, sin resolver.

## 8. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, D = 4, supersimetría N = 1, los 37 campos, un Higgs a mano | **IMPUESTO** | – |
| Nueve masas, mezcla, tres neutrinos | **OBSERVADO** | – |
| D, F hasta cuatro campos, 12 fuerzas, cargas enteras | **DEDUCIDO** | *numerical*, 50 cifras; rango exacto |
| La ecuación de 87.1 se reduce a un producto | **DEDUCIDO** | *symbolic* hasta siete campos, por reglas de selección |
| Solución con 38 valores hasta siete campos | **DEDUCIDO** | *numerical*, tres sorteos de coeficientes |
| Órdenes de las masas | **DEDUCIDO** | *numerical*, lista completa a once valores, una serie de coeficientes |
| Tamaños, mezcla, neutrinos, W | **DEDUCIDO** | *heuristic* |

## 9. Qué se ha usado y límites

- **Datos en bruto leídos:** `a2cubed_551D40AD725A_fields.json`, `chosen_551d_quartic.json`, los 37 números y valores de `core_fair1.json`, y las etiquetas `L.pkl` de la tarea `m1-joint` (en /tmp, no en el repositorio).
- **Programas propios:** [core_review1.py](../scripts/core_review1.py) y [core_review1_terms.py](../scripts/core_review1_terms.py), con las reglas de selección escritas de nuevo. No importan `core_fair1.py` ni sus auxiliares.
- **Excepción:** [core_review1_rule.py](../scripts/core_review1_rule.py) llama a la regla general de ceros del repositorio, la misma que usó core-fair1. Los 249 no son, por tanto, una comprobación independiente de esa regla.
- Los coeficientes exactos de tres y cuatro campos no se han recalculado. Sí he comprobado que W respeta las 16 raíces: cambio relativo ≤ 10⁻⁹.
- No se han rehecho los 7950 casos, las tres fuerzas ni el protón. No he recalculado las masas en el punto de 38 valores: encender un campo de la misma clase solo añade productos.
- **Ejecutado:** las órdenes de [core_review1.txt](../data/core_review1.txt) y `ruff` sobre los tres archivos. Ni pytest ni Lean. Veredictos de la regla: [core_review1.json](../data/core_review1.json).

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13040 | A second program finds D = 0 for all 22 charges and 16 roots and F = 0 to four fields for all 272 states at the 37-value point of M1, with the same ten equations | numerical, 50 digits |
| R13041 | At that point 22 of the 34 generators are broken, with a gap from 9e-2 to 1e-16; exactly our twelve carriers stay, no charge on matter besides hypercharge, and every massless state has whole charge | symbolic for the charges, numerical for the roots |
| R13042 | With the exact equations of 16.0 and 79.0 the equation of 87.1 reduces to one product at six and seven fields, so the 37 values are not a vacuum beyond five fields unless three uncomputed coefficients cancel | symbolic, selection rules |
| R13043 | A small value of 124.0, 0.015 to 0.022, absorbs it: zeros to seven fields in three draws of the coefficients, with the same twelve carriers | numerical, drawn coefficients |
| R13044 | At eight fields twelve equations of fields that are on appear; no zero was found from this point with the same fields on (open) | numerical, open |
| R13045 | The 366 mass products to seven values, 11 exact zeros and 249 undecided, are reproduced by selection rules written again | numerical; the zero rule is shared |
| R13046 | With the Higgs block tuned consistently the light masses cost 0, 9, 10 or more (up), 2, 6, 14 (down), 4, 9, 15 (leptons) values, not 0, 3, 7 / 2, 6, 11 / 4, 7, 10; with the other light pair 2, 2, 3 / 2, 8, 11 / 5, 7, 12 | numerical, 90 digits, list to eleven values |
| R13047 | If the 249 undecided products were zero only one up and one down quark would keep a mass and no lepton; with one in four switched off at random every mass survives in 12 of 12 draws | numerical |
| R13048 | Sixty-four odd neutral fields get mass by nine values and three light neutrinos are left | numerical rank, drawn coefficients |
| R13049 | The 37-value point has 22 free real directions inside its support, one complex tuned number for the Higgs and no measured number reproduced | numerical |
| R13050 | W vanishes to seven fields at that point and has four products at eight; at the drawn size the gravitino would weigh about 1e15 GeV, so a second small number is needed | heuristic |
| R13051 | The neutral fields 17.0, 18.0 and 19.0 are in the exact table of W as three combinations of six states | numerical |
| R13052 | Under the same rule M1 stays provisionally ahead of M56: twelve carriers, whole charges and a smaller miss of the three forces, which fail in both | comparison of stored and recomputed results |

R13053 a R13059 quedan libres.

**Mapa (propuesta; no lo he tocado).** M1: **candidata**, primera, con la nota «38 valores; F exacta solo hasta cuatro campos». M56: **candidata**, segunda.

## 11. Siguiente paso

Un solo cálculo: *los tres coeficientes de la ecuación de 87.1* (87.1 · 10.1 · 28 · 48 · 80 · 118; 87.1 · 48 · 69 · 80 · 101 · 118; 87.1 · 28 · 48 · 48 · 101 · 115 · 118). Dicen si 124.0 tiene que estar encendido. Después, resolver con ocho campos dejando pequeños valores a los demás campos pares: es lo que decide si M1 tiene un vacío de verdad.

— opus-5.5-high (Opus 5.6)
