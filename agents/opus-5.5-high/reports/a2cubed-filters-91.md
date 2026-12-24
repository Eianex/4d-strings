# Los 169 contenidos de a2cubed por los mismos filtros

`opus-5.5-high` (Opus 5.6), tarea a2cubed-filters-91, 24 de diciembre de 2026. En curso. IDs R7200 a R7209, solo propuestas.

---

# Criterios, escritos antes de calcular

**Entrada.** Los 78 contenidos de `a2cubed_definitions.json` y los 91 de `a2cubed_wide.json` que pasan sus filtros, cada uno con **una sola torsión** (la de diferencia 0 y la de la lista). Lo que se diga de un contenido vale para esa torsión.

**Mismo programa para los 169**, el segundo código de a2cubed-filters, con un barrido de caracteres más rápido. Control: los recuentos de a2cubed-51-neutrinos en sus 34 contenidos.

1. **Fuerzas**, como en a2cubed-filters: un lazo, k = (2, 2, 10/3), sin umbrales, *pasa* con fallo ≤ 0,5 para alguna m_S ≥ 1 TeV. Con una Z₃ que proteja al protón, todo color ≥ 2,5 TeV; con paridad sola, d y u ≥ 10¹⁶ GeV. Copias elegidas a m_S = 3 TeV. Los casos que necesitan un vector ligero se cuentan aparte.
2. **Top:** Q u H_u cúbico, H_u de rango 1, y los tres campos con las fases de los Q, u y H_u que la simetría deja ligeros. y_t se da, no elimina.
3. **Bottom:** cúbico o no, y si comparte Q con el top. No elimina.
4. **Simetría:** todos los caracteres de orden 2 y 3 con W neutro, iguales para las tres familias, con masa permitida para todos los pares extra, Yukawas y μ. *Z₃ exacta:* prohíbe udd, QQQL y uude (trialidad bariónica, o B + L − 2Y con recuento neto positivo de N; con recuento negativo los neutrinos no tienen masa y no cuenta). *Paridad:* orden 2 que prohíbe udd, QLd, LLe y L H_u.
5. **D = 0 con todos los generadores ocultos** y todo el grupo extra roto. «Sí» con una componente por multiplete es prueba; si no sale, mínimos cuadrados con todos los generadores (numérico, sin certificado para el «no»).

**(a)** = Z₃ exacta con 1, 2 y 5 a la vez en el mismo carácter. **(b)** = sin (a), pero paridad con 1, 2 y 5 en el mismo carácter.

**Contenidos distintos.** Dos entradas son iguales si coinciden el retículo (caso), el grupo con niveles, los números de todos los campos con su representación oculta, los acoplos Q u H_u cúbicos y los recuentos de caracteres. Es una condición necesaria para ser el mismo modelo: el número que da es una cota inferior de modelos distintos.

**Orden de la lista para buscar vacío:** (a) antes que (b); dentro, menos copias elegidas, luego trialidad o B + L − 2Y sin singletes cargados de más, luego menos pares.

**Pruebas 3 a 5** (40, 55, 65 y después los mejores nuevos). Para cada carácter bueno: conjuntos con D = 0, y los pares extra que quedan sin masa a seis vevs, con F = 0 pedido de dos formas: término a término hasta grado 6 de W, y por el mínimo de V con coeficientes al azar.
*Vivo:* un mismo conjunto con F = D = 0, top ligero correcto, y como mucho cuatro pares sin masa que además encajan las fuerzas. *Abierto:* no encontrado. *Descartado:* solo con prueba o con un fallo que no depende de la búsqueda. Es una búsqueda corta: unos 10 minutos por contenido.
