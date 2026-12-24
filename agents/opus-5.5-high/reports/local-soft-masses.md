# ¿Da S5c el reparto de masas que necesita el punto 3?

Tarea `soft-masses`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa `s5c-joint` (3c518d02), que no está integrado.
Identificadores propuestos: R6310 a R6319.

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
