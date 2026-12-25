# ¿Qué fuerzas ocultas pueden romper la supersimetría y fijar el acoplo en la clase a2cubed?

`opus-5.5-high`, tarea hidden-condense, 25 de diciembre de 2026. IDs propuestos R7260 a R7269. En curso.

# Criterios, escritos antes de calcular

**Palabras.** «Vev»: valor de un campo en el vacío, tamaño típico ε en unidades 1/√α′ = 1,22·10¹⁸ GeV · g_st. «Condensado»: energía que aparece cuando una fuerza oculta se hace fuerte. x = 1/α de la cuerda = 4π Re S; un grupo de nivel k tiene 1/α = k x. Color y débil tienen k = 2: 1/α = 24 es x = 12. ME: Modelo Estándar. χ: la simetría que protege el protón (Z₃ exacta en la clase (a), paridad de materia en la (b)). b = 3C − ΣT; b > 0 se hace fuerte a baja energía.

**Leído antes.** `local-a2cubed-dilaton` (los 78, sin χ ni órdenes de masa), `local-b8-hidden`, `local-alist-hidden`, `local-wide2-filters` (carreras de los 25 de wide-2, sin órdenes de masa), `a2cubed-28-tuned`, `b565-walk`, `local-plane-exchange`. No se repite lo que ya está; se usa como control.

**Entrada.** Los contenidos de clase (a) o (b) de `a2cubed_filters_all.json` (78 + 91) y de `wide2_filters.json` (25). Aparte, los contenidos 10 y E16B8B00F3E2 por la Z₄ᴿ.

1. **Grupos que pueden quedar.** Para cada contenido y cada producto H de subgrupos simples ocultos (regulares, principal, diagonales: los de `a2cubed_dilaton_hidden`), y cada χ con el top cúbico:
   - χ trivial en las raíces de H;
   - materia de H emparejable bajo ME × H × χ (dobletes neutros en número par por carga de χ);
   - D = 0 con todos los generadores: un componente por multiplete, solo singletes de H invariantes bajo χ, y que no quede sin romper nada más que ME × H (ni U(1) ni raíces, incluidas las que llevan hipercarga). El término D de una raíz con hipercarga es cero si solo tienen vev campos neutros; se exige que su vector pese.
   Un «sí» con H hecho de factores o subgrupos regulares es prueba de D = 0. Para principales y diagonales solo se mira el peso cero: queda como «condición necesaria».
   Controles: b8-hidden (con la Z₃, ninguno; sin ella, uno), alist-hidden (ninguno con trialidad), contenido 28 (ninguno), las carreras de wide2-filters.
2. **Masas de la materia oculta.** Con todos los vevs permitidos encendidos, menor orden k ≤ 6 de cada masa con las reglas exactas; emparejamiento completo de menor orden. Es una cota: ningún vacío con ese H y χ la da menor. Se descuenta lo que se comen los vectores rotos cargados bajo H (cuentan v⁻² cada par).
   Si falta alguna masa hasta orden 6: se da el b que queda y se marca «materia ligera».
3. **Escala.** W = C₀ P e^(−2πkx/C), P = [Π m^(2T)]^(1/C) = ε^K, con C₀ de `b8_condensate.py`. m₃/₂ para x = 8, 10, 12 y ε = 0,1, 0,2, 0,3. **Útil** si m₃/₂ está entre 10³ y 10¹² GeV para algún ε ≤ 0,3 y algún x de la ventana 5,6 a 14; **cómodo** si lo está a x = 12, ε = 0,2.
   Umbrales de cuerda donde ya están calculados (28, B8CDD4279DA2, C14C, 36AB, 9096); si no, se dice el margen.
4. **Dilatón.** Un condensado solo: se escapa (R6712), y se dice. Se ordena así:
   - **I**: dos condensados con exponentes distintos, con χ y D = 0, y cociente de prefactores alcanzable: mínimo real con x en 5,6 a 14 y m₃/₂ útil para algún ε ≤ 0,3 con coeficientes de orden uno (cada P con un factor entre 1/10 y 10);
   - **II**: un condensado útil (o varios del mismo exponente) y W₀ pequeña posible: los términos de W hechos con los vevs permitidos tienen un peso común (simetría R aproximada) hasta grado d; W₀ ~ ε^(d+1). «Encaja» si el W₀/P que pide el mínimo sale de algún grado entero ≤ 25 mayor que d;
   - **III**: un condensado, pero la escala no es útil o la materia queda ligera;
   - **IV**: ninguno. Abierto, no muerto.
5. **⟨W⟩ en los vacíos ya resueltos** de 28 y B565D9970A05: se evalúa con sus coeficientes. Dice si W₀ es pequeña de verdad. Sus grupos ocultos rotos o no se leen de ahí.
6. **Z₄ᴿ exacta** (si se confirma; la comprueba otro agente): qué queda de W₀ y m₃/₂. A mano.
7. **Mejor caso:** mínimo del potencial de supergravedad en S (real e imaginaria) con K = −ln(S + S̄) y con la corrección del U(1) anómalo integrado; energía del vacío, m₃/₂, masas de S, y qué pasa con una subida («uplift») puesta a mano. Se dice qué es supuesto. Sin subida calculada no se afirma energía positiva.

Esto ordena contenidos; no descarta ninguno. No se buscan vacíos F = 0 ni se prueban Yukawas. Un «no encontrado» no es «imposible».
