# Auditoría de la regla I (atajo del espín oculto) y su sustitución exacta

Tarea `rule-i-audit`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7640 a R7649 (solo propuestas). Sin PR.
Los criterios de abajo se subieron antes de calcular nada. Lo único mirado antes: el texto de `a2cubed_51_check_rules.py`, los dos
informes del segundo código (`local-b565-second` @ a23ffadd, `local-551d-second` @ 29b6fb72), el de `exact-higher` @ d3839f0c, y un
recuento de los tamaños de los multipletes ocultos de cada archivo `a2cubed_*_fields.json` (sin evaluar ninguna regla).

## Criterios fijados antes de calcular

**Qué sustituye a la regla I.** Para un monomio de estados (componentes) con suma de pesos cero: se toma, para cada estado, su
multiplete completo bajo el grupo oculto (todas las raíces de `c.hroots`, también las que el corte de paridad deja fuera), se forma el
espacio de todos los monomios de peso cero con los mismos multipletes (campos que conmutan: las copias repetidas quedan simetrizadas
solas) y se calcula el núcleo de los operadores de subida de las raíces simples. El monomio se admite si y solo si tiene coeficiente no
nulo en algún vector de ese núcleo. Los operadores se construyen de la lista de campos: módulos de la cadena de cada raíz
(raíz(u(l+1))), signos resueltos sobre Z2, y se COMPRUEBA en cada multiplete que [E_a, F_b] = delta_ab H_a; si un peso se repite
dentro de un multiplete el código se para y lo dice (no se supone nada). El comportamiento antiguo queda tras una bandera.
Variante de control: el mismo cálculo con todas las raíces no abelianas (color e isospín incluidos).

**Pruebas contra el segundo código (igualdad exacta; cualquier diferencia se da con el ejemplo más pequeño).**
1. B565D9970A05: los seis monomios (2,0)(61,0) x [(6,0)(82,2), (6,1)(82,1), (6,2)(82,0)] x [(40,0)(40,3), (40,1)(40,2)] dan "I" con el
   atajo y pasan con la regla exacta; forman un solo invariante con seis coeficientes de igual módulo (núcleo calculado también en
   aritmética racional).
2. 551D40AD725A: los tres ejemplos de su informe (Yukawa Q (34,0) d (102,0) L (5,0) con (23,1)(23,2)(31,2); masa db (77,0) d (30,1)
   con (0,0)(0,5)(101,1)(123,0); W de grado 8 (0,0)(0,5)(1,0)(2,0)(28,1)(101,1)(120,0)(123,0)) dan "I" con el atajo y pasan con la exacta.
3. Cuentas de W sobre los campos pares: B565D9970A05 clase 18, marcados por el atajo y dentro de un invariante verdadero, grados 6 a 10:
   6, 6, 24, 468, 1740 (2244). 551D40AD725A carácter 39: totales dentro de un invariante 16, 13, 10, 51, 107, 269, 608, 2780; marcados
   y dentro 6, 2, 34 en grados 8, 9, 10; no marcados y fuera: 0.
4. Tensores de 551D40AD725A: 28 términos (grado total <= 7) y 1034 (<= 10) marcados y dentro de un invariante; 2 no marcados y fuera (ye, grado 10).
5. Los 298 de B565D9970A05 (4524 del segundo código contra 4226 de `exact-higher`): "resuelto" si cada uno de los términos de
   diferencia queda atribuido a una causa con nombre (tope de grado de un tensor, lista de ceros, patas con carga oculta, regla
   distinta) y las cuentas suman; si queda resto, se da el resto y su ejemplo más pequeño.

**Otras formas de fallo que se buscan.** (a) un multiplete que solo forma singlete (bidoblete, triplete de SU(2) oculto, cualquier
representación con singlete en una potencia simétrica); (b) dos copias antisimétricas en un factor cerradas por otro; (c) factores
SU(3) ocultos; (d) el caso contrario: monomios que el atajo deja pasar y no están en ningún invariante. Para G, S, H, P, N: no se
derivan de nuevo; se comparan las cuentas con las del segundo código, que los programó de su enunciado.

**"Afectado".** Un contenido está afectado si la regla exacta y el atajo difieren en al menos un monomio de la tabla que usó el
resultado (mismos campos, mismos topes de grado). Si no se puede rehacer esa tabla en diez minutos, se da el resultado sobre los
campos neutros hasta el grado que quepa y se dice "no rehecho hasta el grado n". Un contenido sin ningún multiplete con carga bajo
dos factores ocultos ni representación no minúscula se espera no afectado: se comprueba rehaciendo, no se supone.

**Qué puede cambiar de signo.** Términos nuevos solo pueden: subir rangos (un "siempre queda un par sin masa" o un techo pueden caer:
se recalculan los techos baratos con rango genérico, mismos sorteos que el original); romper mu = 0 o F = 0 en un punto guardado
(se evalúa el gradiente de los términos nuevos en el punto si el certificado está en el repositorio); quitar una obstrucción de un
solo término. Un enunciado de existencia con cero certificado de la W antigua pasa a "cero de la W incompleta" si algún término nuevo
tiene gradiente no nulo allí. Lo caro (más de diez minutos) no se rehace: se lista con la orden exacta.

**551D40AD725A, añadidos.** Ley de los sorteos: se lee en el código de `551d-chosen` y se da la fracción "11 de 13" con las dos leyes
(módulos 0,5 a 1,5 y 1/3 a 3), mismo número de sorteos que el original. Ceros de grado 8 y 9: se regeneran con sus órdenes y semillas y
se guardan con nombres de campo (multiplete, componente), V < 1e-50 en precisión cuádruple. Tablas de grado 8 a 10 con las reglas
completas. Las 12 ecuaciones F de un solo término de grado 8 sobre el soporte de 38 campos "sobreviven" si los mismos 12 campos siguen
teniendo exactamente un término de grado 8 y ninguno menor.

**Regla de veredicto (dueño, 25 de diciembre).** Solo (E) experimento y (M) consistencia matemática apartan algo. Nada se aparta aquí
por tener números elegidos. No se rehacen B565D9970A05 clase 18 (salvo los 298) ni C14C91A0588D.

**Límites conocidos de antemano.** Un autor. El espectro viene de las mismas listas de campos. No se calculan coeficientes: solo qué
monomios están permitidos. Un proceso, menos de 2,5 GB.
