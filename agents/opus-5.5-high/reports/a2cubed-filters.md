# Los 78 contenidos de a2cubed por cuatro filtros baratos

`opus-5.5-high` (Opus 5.6), tarea a2cubed-filters, 24 de diciembre de 2026. En curso. IDs R7098 a R7109, solo propuestas.

---

# Criterios, escritos antes de calcular

**Entrada.** Los 78 contenidos con la torsión de diferencia 0, la misma de `data/a2cubed_proton_scan.jsonl`. No repito los barridos de simetrías: tomo sus caracteres guardados y solo clasifico qué son.

* **(a) Fuerzas**, un lazo, k = (2, 2, 10/3), sin umbrales de cuerda (movieron el fallo menos de 0,1 en 16, 18, 28 y 51). Los pares que se come un vector roto se descuentan. Tres suelos: *protegido* (todo color ≥ 2,5 TeV), *paridad* (d y u ≥ 10¹⁶ GeV, el resto del color ≥ 2,5 TeV), *estricto* (todo color ≥ 10¹⁶ GeV).
  *Pasa* si el fallo mínimo en 1/α es ≤ 0,5 para alguna m_S ≥ 1 TeV. Número de copias con masa elegida para ≤ 0,5 con m_S = 3 TeV y las demás en M_s. «Pasa con pocas» es ≤ 4.
  **Vector ligero:** un vector extra de tipo t por debajo de M_s cuenta −2 veces su par (`local-skeptic-3`). Solo se admite si D = 0 con Fayet–Iliopoulos se cumple con campos que no lo rompen (programa lineal). Cuenta como una masa elegida y se da aparte.
* **(b) Top.** Q u H_u cúbico con todas las reglas y un H_u que da rango 1; y_t con la fórmula de R6741. Con Q o u extra el estado ligero depende del vacío: se marca.
* **(c) Bottom.** Q d L cúbico o no, y si usa el Q del top. *Pasa* si no es cúbico o si comparte Q con el top. Orden más bajo si no es cúbico.
* **(d) Protón.** De los caracteres planos guardados: Z₃ B+L−2Y, trialidad bariónica, los que cargan W (R-simetría: la rompe la masa del gravitino, no cuentan como exactos), Z₄ (no cuenta si separa una familia de leptones). *Pasa* con al menos uno que prohíba udd, QQQL y uude, W neutro y las tres familias de leptones conectables. Hexalidad: lo que publique la hermana; aquí solo para supervivientes.

**Superviviente:** pasa (a) con el suelo que permite su simetría, (b) y (d). (c) ordena, no elimina. Como mucho dos siguen a las pruebas 3 a 5 de `a2cubed-16-18`, sin contar 27, 51 y 28.
**Si no hay ninguno**, digo qué par de condiciones choca, con el recuento de cada par, y si hay una razón o es solo estadística de 78 casos.
