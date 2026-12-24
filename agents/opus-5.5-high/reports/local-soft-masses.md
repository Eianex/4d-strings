# ¿Da S5c el reparto de masas que necesita el punto 3?

Tarea `soft-masses`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa `s5c-joint` (3c518d02), que no está integrado.
Identificadores propuestos: R6310 a R6319.

## 0. Resultado de la parte 3 (detalle en §13)

**Cerrado: con los 17 vevs, F = D = 0 a órdenes 4 y 5 y el condensado oculto no caben juntos.** Σ|F|² es siempre al menos 4 m₃/₂² M_P², y hace
falta 3 o menos. Vale para cualquier toro, cualquier coeficiente y también para los otros 383 conjuntos de vevs de `s5c-decision`. *Symbolic, con métrica 1.*

* Con los límites de control, el mínimo que encuentro es 12, 14 y 17 m₃/₂² M_P² en los toros 1, 2 y 3. *Numerical.*
* **m₃/₂ no puede venir solo de ese condensado.** El punto 3 se queda sin origen conocido para su m_S.

## 0b. Resultado de la parte 2 (detalle en §11)

**Veredicto por la regla de §10: indeciso. No he calculado las masas que se pedían, y el punto 3 tiene un problema anterior.**

1. **La amplitud pedida no da la masa.** El término (3,2)·(3,2)‾·s·s̄ solo da masa cero. *Numerical.*
2. **Corrige la parte 1:** si m₃/₂ viene del condensado oculto, las reglas permiten que los fermiones X reciban masa del orden de m₃/₂, sin
   supresión por vevs. *Symbolic que está permitido; heuristic el tamaño.* El coeficiente no lo ha calculado nadie.
3. **Con ese coeficiente en un rango,** el mejor mecanismo (dilatón) pasa del 0,4 al 2 % en el rango central y del 6 al 11 % en el más ancho.
4. **Con ese condensado, los puntos 1, 2 y 3 no son vacíos.** La masa oculta depende de los vevs y empuja por direcciones que F = D = 0
   deja libres. *Numerical, con métrica 1 y añadido después de la regla.* Hay que resolver esto antes que las masas.

## 1. Resultado de la parte 1

**Veredicto por la regla escrita antes: indeciso. Mi lectura: el punto 3 cae salvo una casualidad.** Ningún mecanismo da por sí solo
los tripletes ligeros y el par (3,2) pesado. *Numerical con entradas heuristic.*

1. **Los sobrantes son de dos clases, y no se mezclan a ningún orden.** Un octete y un triplete sin torcer (los llamo U), y otro
   octete, otro triplete y el par (3,2), los tres del sector θ³ (los llamo X). *Symbolic.*
2. **W no les da masa hasta orden 18.** Todo lo demás viene de romper la supersimetría.
3. **El triplete U sale pesado, no ligero:** de 1,7 a 4,3 veces m₃/₂ en la mediana, según el mecanismo. Es la dirección mala.
4. *(Incompleto: ver §0, punto 2.)* **Los fermiones X no reciben masa del potencial de Kähler sin vevs.** Empiezan a orden 2 en los vevs. Lo natural es que el (3,2)
   sea más ligero que m₃/₂, que también es la dirección mala.
5. **Para pasar hace falta que el fermión (3,2) pese casi m₃/₂ y el del triplete X, muchísimo menos.** En los sorteos que pasan, el
   cociente entre los dos va de 10 a 96 (del 5 al 95 %). Los dos salen del mismo sector y al mismo orden.

| mecanismo | pasan, prueba A | pasan, prueba B | veredicto |
|---|---:|---:|---|
| dilatón | 0,3–0,8 % | 1,1–2,0 % | solo con ajuste |
| módulos del plano 3, puro | 0 | 0 | no: escalares con masa² negativa |
| mezcla | 0,4–0,6 % | 0,7–1,2 % | solo con ajuste |
| condensado oculto, F del dilatón sin rebajar | 0,3–0,7 % | 0,005–0,03 % | A con ajuste; B no |
| término D del U(1) anómalo (sobre la mezcla) | igual que la mezcla | 0,3–0,4 % | no toca los sobrantes |

El intervalo recorre los tres sorteos de masas de los pares de `s5c-joint`. En A solo los sobrantes llevan la masa del mecanismo; en B,
todas las superpartículas.

**Qué número lo decide:** el coeficiente de Kähler de orden |v|² que da masa al (3,2) y al triplete X. Con la regla llegaba hasta 1. Si se
queda en 0,34, que es la mayor corrección |v|² medida en ese punto, pasa como mucho el 0,015 % en A y el 0,085 % en B: **el punto cae
con todos los mecanismos.** Si llegara a 3, pasaría del 4 al 10 % con dilatón o mezcla. *Esta comparación la añadí después de la regla
y no cambia su veredicto.*

**Hipótesis que hay que leer con esto.** Ningún mecanismo está derivado en S5c. El dilatón no está fijado (`local-dilaton`), así que m₃/₂
es un dato. Todo depende de que el punto 3 sea correcto, que comprueba `s5c-point3`.

## 2. La tabla de los 27 repartos

`s5c-joint` no guardó las masas de los pares. Entran solo por tres números: dos sumas de logaritmos y la masa oculta. Los he ajustado a
los seis números que sí guardó por sorteo; el error máximo es 10⁻⁸. Con ellos y las funciones del repositorio (`balance`):

* **Pasan los mismos 3 de 27 en los tres sorteos:** tripletes a m_S/3 y (3,2) a 3 m_S, con los octetes en cualquier valor. Reproducido.
* Los umbrales corregidos de `local-thresholds` cambian solo la parte común. Las diferencias, que son lo que entra aquí, no cambian.

Efecto de multiplicar una masa por e (2,72):

| | 1/α₁ | 1/α₃ |
|---|---:|---:|
| cada octete | +0,004 | +0,50 |
| cada triplete | −0,249 | −0,359 |
| par (3,2) | +0,429 | −0,203 |

**La región que pasa, como desigualdades.** T₁ y T₂ son los tripletes, O₁ y O₂ los octetes y P el par, todos divididos por m_S:

* 0,429 ln P − 0,249 ln(T₁T₂) ≥ 0,65 a 0,71
* |0,50 ln(O₁O₂) − 0,36 ln(T₁T₂) − 0,20 ln P − (0,07 a 0,44)| < 2

La segunda se arregla con los octetes. La primera manda:

| los dos tripletes | (3,2) mínimo |
|---|---|
| m_S/3 | 1,3 a 1,5 m_S |
| m_S | 4,6 a 5,3 m_S |
| 2 m_S | 10 a 12 m_S |

## 3. Qué son los sobrantes

| campo | sector | momento H | peso en el plano 3 | carga bajo los U(1) rotos | masa en W |
|---|---|---|---|---|---|
| octete U, triplete U | sin torcer | (0, 0, −1) | −1, y término holomorfo | 0 | orden 18 |
| octete X, triplete X, (3,2) | θ³ | (−½, 0, −½) | −½ en T y en U | 0 | orden 18 |

* **Mezcla U–X:** prohibida en W y en Kähler a todos los órdenes. *Symbolic.*
* **Por qué orden 18.** La masa pide las mismas cargas que un término de W. Con estos 17 vevs, cada término de orden 4 o 5 de W lleva un
  campo apagado (3, 5, 6 o 28). *Symbolic, programa entero.*
* **Tamaño de esa masa:** de 5·10⁴ a 10⁹ GeV según el coeficiente. Es como mucho un 1–2 % de m_S = 7–8·10¹⁰ GeV.
* **El (3,2) solo lleva hipercarga** fuera de color y débil. Por eso ningún término D lo toca.

## 4. Quién da masa a cada cosa

**Los escalares** reciben masa blanda directamente. **Los fermiones no.** Necesitan un término tipo μ:

* **Fermiones U: a orden cero.** El potencial de Kähler exacto del plano 3 contiene (C + C̄)², como en hep-ph/9508258, ec. (55). Da
  μ = m₃/₂ [1 + √3 cos θ (e^{iγ_T}Θ_T + e^{iγ_U}Θ_U)]. Con dilatón, μ = m₃/₂ justo.
* **Fermiones X: a orden 2 en los vevs.** Las reglas de carga permiten el término sin vevs, pero la amplitud es cero. Solo hay dos campos de
  giro Z₂ en el plano 1, sin zonas de momento, y el giro continuo de ese plano se conserva. *Symbolic, argumento propio.* **Corrige a
  `vacuum-v18` §2.1**, que ponía al (3,2) en «orden 0, ≈ m₃/₂».
* **Los campos apagados** (3, 5, 6 y 28) se mueven un poco al romper la supersimetría y dan otra masa a los X, también de orden |v|² m₃/₂.
* **Un lazo** con gauginos da del orden del 1 % de m₃/₂, y solo si hay un término B.

**Escalares U.** Sus dos mitades salen con masa² 0 y 2(m² + |μ|²), sea cual sea el mecanismo. La mitad ligera sube al bajar de M_s a
m_S por los gauginos. **Escalares X:** m₃/₂²(1 − ³⁄₂ cos²θ), más μ y B.

He comprobado estas fórmulas derivando con números el potencial de supergravedad completo en tres direcciones al azar: coinciden al 0,1 %.

## 5. Por mecanismo

Masa eficaz mediana en m_S, en unidades de m₃/₂, bajando a un lazo desde M_s:

| | octete U | octete X | triplete U | triplete X | (3,2) |
|---|---:|---:|---:|---:|---:|
| dilatón | 2,4 | 0,44 | 1,7 | 0,32 | 0,38 |
| mezcla | 3,2 | 0,35 | 2,3 | 0,25 | 0,30 |
| condensado | 6,0 | 1,1 | 4,3 | 0,74 | 0,89 |

Las columnas X dependen del rango elegido para el número sin calcular.

* **Dilatón.** Sin parámetros para los U. Quedan tres masas de fermiones X y tres términos B. El mejor caso llega a −1,84 en 1/α₁ (prueba A).
* **Módulos puros.** Los escalares de θ³ tienen masa² = −½ m₃/₂². Ahí están también los Q, uᶜ y eᶜ. Hace falta cos²θ < ⅔.
* **Mezcla.** Cuatro parámetros más: θ, el reparto T–U y dos fases. El 42 % de los sorteos tiene un escalar inestable.
* **Condensado.** Su fórmula da un F del dilatón 26 veces m₃/₂, incompatible con energía cero sin una fuente ajena. Con esa fuente, los
  gauginos pesan unas 10–14 veces m₃/₂ y arrastran a los escalares, no a los fermiones. Sin ella, la energía positiva vuelve
  inestables los octetes o tripletes U.
* **Término D.** Efecto exactamente cero en los sobrantes. Cambia los escalares de quarks y leptones y, con |D| de hasta 3 m₃/₂², vuelve inestable
  el 89 % de los sorteos.

**Si el triplete U estuviera en m_S/3 por otra causa,** pasaría del 6 al 13 % con dilatón o mezcla y del 19 al 23 % con el condensado (prueba A).
Una causa posible es que el umbral del grupo oculto dependa de ese campo. No está calculada. *Añadido después de la regla.*

## 6. La energía que sobra, aparte

F = D = 0 llega solo hasta orden 16. El término mayor de W que cabe en los 17 vevs es de orden 18, y sus vevs multiplican 3·10⁻¹⁴.

| coeficiente supuesto | √F (GeV) | V / (m₃/₂² M_P²) | W/M_P² (GeV) |
|---|---:|---:|---:|
| 1 | 3·10¹² | 2·10⁻⁹ | 2·10⁴ |
| 1,3¹⁵ = 51 (regla del repositorio) | 2·10¹³ | 4·10⁻⁶ | 10⁶ |
| 1,95¹⁵ = 2·10⁴ (límite de control) | 4·10¹⁴ | 0,8 | 5·10⁸ |

* **No es el origen de m_S.** m₃/₂ viene aquí del condensado oculto, puesto a mano como dato. El W de orden 18 da menos del 1 % de esa masa.
* **En el caso extremo V sí sería comparable** a m₃/₂²M_P², y entonces habría que añadirla a las masas blandas. No lo he hecho.
* Los coeficientes de orden 18 no están calculados. *Heuristic.*

## 7. Estado y límites

| afirmación | estado |
|---|---|
| sectores, cargas, órdenes en W, sin mezcla U–X, término D nulo | symbolic |
| 3 de 27 y desigualdades | numerical, dadas las hipótesis de `s5c-joint` |
| fórmulas de masas blandas | literature (hep-ph/9508258, hep-th/9303040) y numerical |
| fermiones X sin masa de Kähler a orden cero | symbolic, un solo argumento |
| fracciones que pasan | numerical, con rangos elegidos; no son probabilidades |
| masa de los fermiones X | conjecture: solo un rango |
| energía residual | heuristic |

* La fracción que pasa depende del reparto elegido. Por eso doy también las desigualdades.
* Un lazo entre M_s y m_S para las masas, sin Yukawas ni vevs, y logaritmos a un lazo en m_S. Un 35 % de los casos B del condensado queda fuera de
  la tabla de fuerzas y está extrapolado.
* Supongo que W no depende de los octetes y tripletes U. No he movido el toro ni los vevs.
* Las masas de los pares vienen de sorteos de `s5c-joint`, no las he recalculado.
* No he ejecutado pytest, Lean ni GitHub Actions. `ruff check` pasa.

**Referencias abiertas:** hep-ph/9508258 y hep-th/9303040 (fórmulas).

## 8. Títulos propuestos, reproducir y siguiente paso

* **R6310** *S5c, 17-vev support: octets, triplets and the (3,2) pair have no superpotential mass below order 18, and the untwisted and theta^3 copies do not mix at any order* (symbolic)
* **R6311** *S5c: the leftovers carry no charge under the broken U(1), so no D-term splits them* (symbolic)
* **R6312** *S5c: untwisted octet and triplet get a fermion mass m_3/2 [1 + sqrt3 cos(theta)(...)] from the plane-3 Kahler potential; the theta^3 octet, triplet and (3,2) get none without vevs* (symbolic; corrects vacuum-v18)
* **R6313** *S5c point 3: the forces need 0.43 ln P - 0.25 ln(T1 T2) >= 0.65-0.71 in units of m_S; 3 of 27 patterns pass, reproduced* (numerical)
* **R6314** *S5c point 3: no mechanism of supersymmetry breaking gives the pattern without tuning; pure plane-3 moduli breaking is tachyonic; the rest pass in at most 2 per cent of the range, with the (3,2) fermion 10 to 100 times heavier than the theta^3 triplet* (heuristic)
* **R6315** *S5c point 3: residual V from order 18 between 2e-9 and 0.8 of m_3/2^2 M_P^2, for coefficients between 1 and the control limit* (heuristic)

```
python agents/opus-5.5-high/scripts/e6_s5c_soft_forces.py JOINT.json     # 10 min
python agents/opus-5.5-high/scripts/e6_s5c_soft_masses.py JOINT.json     # 1 min
```

`JOINT.json` es `data/e6_s5c_joint.json` de `s5c-joint` (3c518d02). `PYTHONPATH=src:agents/opus-5.5-high/scripts`. Menos de 200 MB previstos; no medido.

**Siguiente paso exacto** *(sustituido por el de §11: esta amplitud no da la masa)***:** calcular en el punto 3 la amplitud de cuatro puntos del término holomorfo de Kähler (3,2)·(3,2)‾·s·s̄, y la misma del
triplete X, sumadas sobre los 17 vevs. Es la clase de amplitud de `e6_s5c_kahler.py`, con los cambios de imagen en los planos 1 y 3. Hace falta
también la contribución de los campos 3, 5, 6 y 28. **Con esos números se repite la prueba y deja de haber un rango.** El 95 % de los sorteos
que pasan tiene el fermión (3,2) por encima de unos 0,3 m₃/₂ y un cociente con el triplete X mayor que 10. Si no se llega ahí, el punto 3 cae casi con seguridad.

## 9. Regla, escrita y subida antes de calcular

**Qué se sabía ya al escribirla.** Los informes; las cargas, sectores y momentos de los sobrantes, leídos de
`e6_v21_fields.json`; que en los 17 vevs W no da masa a ninguno hasta orden 7; y que los sobrantes no llevan carga bajo los U(1)
rotos. Ninguna masa ni ningún fallo de las fuerzas está calculado todavía.

**Notación.** m = m₃/₂. Todo a la escala M_s con energía del vacío cero, y de ahí baja a m_S con un lazo.
F del dilatón: √3·m·sen θ. F de los módulos del plano 3: √3·m·cos θ, repartida entre T y U con un ángulo y dos fases.

**Masa eficaz.** Cada sobrante entra en las fuerzas con ln M = 2/3 ln(fermión) + 1/6 ln(escalar 1) + 1/6 ln(escalar 2).

**Prueba de fuerzas.** La misma de `s5c-joint`: m_S = m₃/₂, umbrales y pares del punto 3, |fallo| < 2 en 1/α₁ y en 1/α₃ a la vez.
Se hace de dos maneras:

* **A:** solo los sobrantes llevan la masa del mecanismo; lo demás a m₃/₂, como en `s5c-joint`.
* **B:** también gauginos, escalares, higgsinos y el segundo doblete.

**Mecanismos y rangos.** No se cambian después.

| mecanismo | rango |
|---|---|
| dilatón | cos θ = 0 |
| módulos del plano 3, puro | cos θ = 1; ángulo T–U y fases uniformes |
| mezcla | cos²θ uniforme en (0, 1); lo demás igual |
| condensado oculto | el F del dilatón que da la fórmula del condensado, sin rebajarlo; F de los módulos como en la mezcla |
| término D del U(1) anómalo | se suma a cada uno: cargas exactas por D, |D| hasta 3 m² |

Números que nadie ha calculado, iguales para todos: la masa de los fermiones que W no da y Kähler solo permite con vevs,
|μ|/m log-uniforme entre 0,01 y 1 e independiente para cada sobrante; su B/(μ m) uniforme entre 0 y 3. El suelo de 0,01 es el
tamaño de un lazo. El techo de 1 es unas tres veces la mayor corrección |v|² medida en el punto 3 (0,34).

Un sorteo con un escalar de masa al cuadrado negativa en m_S cuenta como fallo, y se da aparte cuántos son.

**Veredicto por mecanismo,** según la fracción de sorteos que pasa: 5 % o más, «sale sin ajustar»; entre 0,1 % y 5 %, «solo con ajuste»;
menos, «no».

**Veredicto del punto 3:**

* **cae** si todos los mecanismos dan «no» en A y en B;
* **sobrevive** si alguno da «sale sin ajustar» en A y en B;
* **indeciso** en otro caso, diciendo qué número lo decidiría.

Ningún mecanismo está derivado en este modelo. Que uno encaje no dice que sea el que ocurre, y no lo elegiré por eso. El dilatón no está
fijado (`local-dilaton`): m₃/₂ entra como dato.

**Dos métodos** para lo que decide: las masas blandas por fórmula y derivando el potencial de supergravedad con números; el fallo de las
fuerzas con mi función frente a los números guardados de `s5c-joint`.

## 10. Parte 2: regla, escrita y subida antes de calcular

**Lo que ya sé al escribirla.** Lo que piden las fuerzas (§2), y que con un techo de 3 para |μ|/m pasa del 4 al 10 % con dilatón o mezcla.

**Un error de planteamiento mío, visto sobre el papel antes de calcular.** El encargo pide la amplitud (3,2)·(3,2)‾·s·s̄. Esa amplitud no
da la masa. Un término h·(3,2)·(3,2)‾·s·s̄ del potencial de Kähler se quita con el cambio s → s(1 − h·(3,2)·(3,2)‾). Por eso no tiene parte
de contacto en el laboratorio, y solo importa junto con la dependencia de W. Además, m₃/₂ viene del condensado, W ∝ (Λ⁸ m_h)^{1/3}, y la masa oculta m_h
también puede llevar el factor 1 + c′·(3,2)·(3,2)‾. Eso da |μ|/m = |c′|/3 **sin** supresión por vevs. La parte 1 no lo contó.

**Qué se calcula**

1. Segunda derivación del cero sin vevs.
2. Con el potencial de supergravedad en números: el término h solo da masa cero; con m_h da c′/3. Si no sale, paro y lo digo.
3. Si las reglas permiten (3,2)·(3,2)‾ y sus análogos en la masa oculta, y a qué orden.
4. Los campos apagados: su desplazamiento en el punto 3 con los coeficientes de W guardados, para el dilatón.

**Prueba de fuerzas.** A, B, mecanismos, términos B y umbrales de 5 % y 0,1 %, como en §9. Cambia solo esto: cada sobrante recibe un número complejo
λ = c′/3, independiente, con fase uniforme. En los U se suma a la fórmula de §4; en los X es la masa entera. |λ| es log-uniforme en tres
rangos: 0,3 a 3 (central), 0,1 a 3 y 0,3 a 10. El central sale de dos campos más en un acoplo: (1,3 a 1,95)² en unidades de la cuerda,
entre 3κ² = 1,4, con un margen de 3 a 4 hacia abajo por cancelaciones.

* **Cae:** todos los mecanismos dan menos del 0,1 % en A y en B en los tres rangos.
* **Sobrevive:** un mismo mecanismo da 5 % o más en A y en B en los tres rangos.
* **Indeciso:** lo demás.

Si en el paso 3 el factor resulta prohibido, λ es cero y se usa solo lo calculado de orden |v|².

## 11. Parte 2: resultado

**Notación.** X·X̄ es un par de sobrantes. h es el coeficiente de X·X̄·|s|² en el potencial de Kähler. c es el de 1 + c·X·X̄ en la masa oculta
m_h, y k el mismo factor en los demás términos de W. λ es la masa del fermión dividida entre m₃/₂.

**El cero sin vevs, por segunda vía.** Conté los modos cero de ∂X en el plano 1. Con solo los dos campos de giro del par hay 0 y 0, así que la
amplitud es nula. Al añadir s y s̄ hay 1 y 1, y deja de serlo por esta razón. Coincide con el argumento de simetría de la parte 1. *Symbolic.*

**Qué da masa.** Derivé con números la masa del fermión en supergravedad. Coincide con las fórmulas con un error menor que 10⁻⁶:

| caso | λ |
|---|---|
| solo h, W constante | 0 |
| masa oculta con c | c/3 |
| masa oculta con c y h | (c − h)/3 |
| lo mismo, con s fijado por un campo apagado | c/3 + h·s² − k·(1/3 + s²) |

**Qué permiten las reglas.** La masa oculta aparece a orden 3 en los vevs, en dos términos: s₈s₂₁s₂₆ y s₈s₂₂s₂₅. Los cinco pares de sobrantes caben en
esos mismos términos, sin vevs de más. El recuento de modos cero del plano 1 tampoco los prohíbe. *Symbolic: permitido, no calculado.*

**Los campos apagados** 3, 5, 6 y 28, por unidad de k y sumando los términos en valor absoluto, o sea como cota:

* Con dilatón, sin la masa oculta: unos 0,09. *(Corregido en la parte 3: antes ponía de 0,02 a 0,2, porque faltaba g_st en los acoplos de orden 5.)*
* Con el empuje de la masa oculta: unos 3. Tampoco lleva supresión, y puede pasarse del rango central.

**Prueba de fuerzas.** Porcentaje de sorteos que pasa. El intervalo recorre los tres sorteos de los pares y dos semillas:

| mecanismo | λ de 0,3 a 3: A / B | λ de 0,1 a 3: A / B | λ de 0,3 a 10: A / B |
|---|---|---|---|
| dilatón | 0,4–0,9 / 1,1–2,0 | 1,4–2,7 / 3,0–4,8 | 6,3–8,5 / 8,5–11 |
| módulos, puro | 0 / 0 | 0 / 0 | 0,5–0,9 / 0 |
| mezcla | 0,2–0,4 / 0,5–1,0 | 0,9–1,7 / 1,8–2,8 | 3,5–4,6 / 4,6–5,8 |
| condensado | 0,05–0,14 / 0–0,01 | 0,3–0,6 / 0,02–0,04 | 1,0–2,0 / 0,03–0,14 |
| U(1) anómalo | como la mezcla / 0,3–0,5 | como la mezcla / 0,6–0,8 | como la mezcla / 1,2–1,5 |

* No cae: dilatón y mezcla superan el 0,1 %. No sobrevive: ninguno llega al 5 % en los tres rangos. Por eso, **indeciso**.
* En el rango central, los sorteos que pasan con dilatón tienen el (3,2) entre 1,6 y 3 m₃/₂ y el triplete X cerca de 0,3–1,2 m₃/₂.
* El rango decide la fracción. No son probabilidades.

**El problema del vacío.** *Añadido después de la regla; no cambia el veredicto.* Como m_h depende de los vevs, W del condensado tiene pendiente en s₈, s₂₁,
s₂₂, s₂₅ y s₂₆. Los campos apagados y los U(1) absorben parte. Quedan cinco direcciones libres. En ellas, Σ|F|² dividido entre 3 m₃/₂² M_P², que debería ser 1 o menos:

| | punto 1 | punto 2 | punto 3 |
|---|---:|---:|---:|
| un solo término en m_h | 281 | 220 | 232 |

*Corregido en la parte 3.* Aquí había una segunda fila, «la mezcla que más lo reduce: 16, 12 y 172». **Era falsa.** Con F = 0 exacto los dos términos de m_h
son proporcionales, y ninguna mezcla cambia el resultado. Salía del pequeño error de F en los puntos guardados. Quitando ese error quedan 294, 229 y 249.

* Con F tan grande, la energía no es cero y m_S = m₃/₂ deja de valer. También dejan de valer las fórmulas de masas que uso en la tabla.
* El número es grande sobre todo porque varios de esos vevs están en 0,01–0,07. Otros vevs lo bajarían; no lo he buscado, porque moverlos queda
  fuera del encargo.
* Si m₃/₂ tuviera otro origen, este problema no estaría, y tampoco la masa c/3.

**Puntos 1 y 2.** Tienen los mismos 17 vevs encendidos, así que las reglas y el problema del vacío valen igual. No he repetido en ellos la prueba de fuerzas.

**`s5c-point3`.** Sigue parcial (b75c4597), sin veredicto. Avisa de un posible fallo que subiría δ de 0,50 a 0,85. No he usado su métrica porque la
amplitud que la necesitaba no da la masa.

**Límites**

* El coeficiente c no está calculado: sería una amplitud de siete puntos. Tampoco si el umbral del grupo oculto depende de X·X̄.
* La masa escalar B de los U con λ sigue la fórmula de §4 con la nueva μ. Es una hipótesis.
* Métrica 1 para los vevs en el cálculo del vacío. Los coeficientes de W son los de `s5c-joint`.
* Comprobado: con el código ampliado, la prueba A del dilatón de la parte 1 sale igual. `ruff check` pasa. Sin pytest, Lean ni GitHub Actions. Memoria no medida.

**Títulos propuestos**

* **R6316** *S5c: a Kahler term X Xbar s sbar alone gives no fermion mass; a factor 1 + c X Xbar in the hidden quark mass gives c m_3/2 / 3* (numerical)
* **R6317** *S5c, 17-vev support: the selection rules allow every leftover pair in the hidden quark mass at the same order 3 as the mass itself; corrects the "order v^2" of R6312* (symbolic)
* **R6318** *S5c point 3: with that coefficient between 0.1 and 10 the force test stays undecided; dilaton breaking passes in 0.4 to 11 per cent of the draws* (heuristic)
* **R6319** *S5c points 1-3: with the hidden condensate as the origin of m_3/2, sum |F|^2 along the free directions is about 230 to 290 times the zero-energy value, so they are not stationary* (numerical, unit metric; corregido en la parte 3)

```
python agents/opus-5.5-high/scripts/e6_s5c_hidden_mass.py JOINT.json     # 10 s
```

`PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics`.

**Siguiente paso exacto:** buscar vevs con F = D = 0 donde también se anule la pendiente del condensado en las cinco direcciones libres, y
repetir allí top, pares y fuerzas. Si no existen, m₃/₂ no puede venir de este condensado en S5c con estos 17 vevs.

## 12. Parte 3: argumento y regla, escritos y subidos antes de calcular

**Pregunta.** Con los 17 vevs, ¿pueden cumplirse a la vez F = D = 0 (órdenes 4 y 5) y un condensado estacionario, con Σ|F|² ≤ 3 m₃/₂² M_P²?

**Lo que ya sé al escribirla.** En papel me sale que no. W = Σφ_a P_a(s) + w, con φ_a los campos apagados y w ∝ m_h^{1/3} el condensado. Doy peso 1 a
los vevs, salvo peso 0 al 31, y a cada φ_a el peso opuesto al de P_a. Los términos de W pesan 0 y los dos de m_h pesan 3. Sumando p_i s_i F_i:

    Σ p_i s_i F_i = w + W Σ p_i |s_i|²,   y Cauchy da   Σ|F|² / |W|² ≥ (1 + a)²/a ≥ 4 > 3,   con a = κ² Σ|s_i|² sin el 31.

Vale con W ≈ w, cualquier toro y cualquier coeficiente. No usa D = 0 ni la ecuación del dilatón: F_S², F_T² y D² solo suman.

**Supuestos por comprobar:** esos pesos con los monomios exactos; ningún término de W o m_h de orden 6; métrica 1, con el tamaño de corrección que
haría falta para romperlo; φ_a pequeños, con el valor que haría falta para romperlo.

**También he visto un fallo mío en la parte 2:** olvidé el factor g_st de los acoplos de orden 5. Hay que rehacer las «mezclas mejores» 16, 12 y 172.

**Regla.** R es Σ|F|²/(3|W|²) solo de los vevs, con φ_a en su mejor valor.

* **Cerrado:** los pesos salen exactos, y ninguna minimización (al menos 10 por punto, F = D = 0 y límites de control de `s5c-joint`) baja de R = 1
  ni de la cota. La corrección de métrica necesaria tiene que superar el límite δ < 0,5.
* **Abierto:** cualquier minimización con R ≤ 1. Entonces busco vevs como pide el paso 3.
* **Indeciso:** los pesos salen pero falla otro supuesto. Se dice cuál.

Si una minimización baja de la cota, el argumento o el código está mal: paro y lo digo.

## 13. Parte 3: resultado

**Veredicto por la regla de §12: cerrado.** No he buscado otros vevs ni otros toros (paso 3 del encargo), porque la cota vale para todos.

**La demostración.** Notación de §12: κ² = g_st²α′/4 y a = κ² Σ|s_i|², sin contar el vev 31.

1. Con peso 1 para cada vev y 0 para el 31, los dos o cuatro términos de cada P_a pesan lo mismo (3 o 4). Los dos de m_h pesan 3.
2. Por eso, donde P_a = 0, los campos apagados desaparecen de la suma: Σ p_i s_i F_i = W(1 + a). Los dos sumandos son positivos, así que nada los cancela.
3. Por Cauchy, Σ|F|²/|W|² ≥ (1 + a)²/a. Esa función nunca baja de 4.

*Symbolic.* Un programa lineal encuentra pesos entre 0 y 1 en los 384 conjuntos de vevs, así que la cota vale en todos.

**Comprobación.** R es Σ|F|²/(3|W|²) solo de los vevs; hace falta R ≤ 1. Doce minimizaciones por toro con F = D = 0 y vevs entre 0,01 y el límite
de control, y seis sin D ni límite:

| | toro 1 | toro 2 | toro 3 |
|---|---:|---:|---:|
| R en el punto guardado | 294 | 229 | 249 |
| cota de R con D = 0 y control, para cualquier W | 1,84 | 2,17 | 2,66 |
| **mínimo de R con F = D = 0 y control** | **3,9** | **4,5** | **5,7** |
| mínimo de R con F = 0 solo (vevs hasta 5) | 1,3335 | 1,3335 | 1,3335 |

* La última fila es el control: la cota absoluta es 4/3, se alcanza y no se cruza.
* El mínimo solo mira R. En él no he comprobado top, pares ni fuerzas.
* Para llegar ahí basta mover los vevs, pero no se baja de 3,9.

**Supuestos, uno a uno**

| supuesto | estado |
|---|---|
| W y m_h no tienen términos de órdenes 6 a 8 y 4 a 7, respectivamente | symbolic |
| w ∝ m_h^{1/3}: SU(3) con un solo par 3 + 3̄ | literature, sin referencia abierta aquí |
| dilatón, módulos del toro, U(1) anómalo | no hacen falta: sus F² y D² solo suman |
| métrica 1 para los vevs | para llegar a R = 1, un término cuártico tendría que cambiarla entre 2,2 y 3,1 veces su valor; el límite de control es δ < 0,5 |
| campos apagados pequeños | harían falta de unos 0,18/√α′, como los vevs grandes; con masas ≥ 4·10⁻⁴/√α′ se quedan por debajo de 0,01 M_P. Heuristic |
| P_a exactamente cero | los puntos lo cumplen al 0,4 %; lo he impuesto retocando los coeficientes en esa medida |

**El orden 18.** La pregunta es sobre los órdenes 4 y 5, pero ese es el siguiente término de W. Mi argumento solo no lo descarta. Junto con el peso R de
`local-dilaton` y la F del dilatón, sí:

* Σ|F|² ≤ 3 pide |w| ≤ 0,11 |W|, porque la F del dilatón es unas 26 veces w. Entonces casi todo W sería de orden 18.
* La simetría R da a ese W peso 4 y pide |w/5 + 4W₁₈ + pequeño| ≤ 0,4 |W|. Pero vale al menos 3,5 |W|. *Heuristic: usa la fórmula del dilatón a nivel árbol.*
* Por tamaño no basta para descartarlo: con coeficientes en el límite de control podría llegar a m_S si los vevs suben al tope.

**Qué queda como origen de m₃/₂**

| origen | en S5c |
|---|---|
| condensado de SU(3) solo | cerrado aquí |
| condensado y orden 18 | cerrado con la F del dilatón (arriba y `local-dilaton`) |
| segundo condensado | no hay: en el toro genérico, SU(3) es el único grupo oculto; en el racional los otros no se hacen fuertes con su materia (`local-dilaton`) |
| un W₀ constante, de peso cero | no contradice la cota. El condensado sería entonces una parte pequeña. No se conoce ninguna fuente en el modelo |
| vacíos con campos impares | sin mirar; quedan fuera de los pesos |

`local-dilaton` propone como fuente de W₀ las líneas de Wilson con invariante de Chern–Simons fraccionario. Sigue siendo *conjecture*: no sé si las de S5c lo tienen.

**Consecuencias**

* m_S = m₃/₂ con la escala del condensado, que usa `s5c-joint`, no sale de un vacío. En esos puntos m_S es un dato puesto a mano.
* Top, charm, bottom, tau y masas de pares no usan el condensado. La prueba de fuerzas sí, a través de m_S.
* La masa c·m₃/₂/3 de la parte 2 era para m₃/₂ solo del condensado. Con un W₀ aparte baja en proporción a w/W. No la he rehecho.

**Errores míos corregidos.** Faltaba g_st en los acoplos de orden 5 de `e6_s5c_hidden_mass.py`, y las mezclas 16, 12 y 172 eran falsas (§11). Al rehacerlo, la
tabla de fuerzas de la parte 2 sale idéntica. Mi primera versión de este cálculo daba mínimos sin sentido por una proyección mal condicionada; la corregí antes de
usar ningún número.

**Títulos propuestos**

* **R6530** *S5c, all 384 supports: with W of order 4-5 and one hidden SU(3) condensate w ~ m_h^(1/3), sum |F|^2 >= 4 |W|^2 for any torus and any coefficients, so V > 0 and m_3/2 cannot come from that condensate alone* (symbolic, unit metric)
* **R6531** *S5c points 1-3: least sum |F|^2 / (3 |W|^2) with F = D = 0 inside the control window is 3.9, 4.5 and 5.7; without D and window it saturates 4/3* (numerical)
* **R6532** *S5c: adding W of order 18 does not help once the dilaton F-term and the R weight of R6390 are used* (heuristic)

```
python agents/opus-5.5-high/scripts/e6_s5c_condensate_slope.py JOINT.json     # unos 2 min
```

`PYTHONPATH` como en §11, más la carpeta de `e6_s5c_top.py`. `ruff check` pasa. Sin pytest, Lean ni GitHub Actions. Memoria no medida.

**Siguiente paso exacto:** mirar si las líneas de Wilson de S5c tienen invariante de Chern–Simons fraccionario, y qué W₀ darían. Es la única fuente nombrada que
la cota no cierra. Si es cero, S5c se queda sin origen de m₃/₂ con campos pares.
