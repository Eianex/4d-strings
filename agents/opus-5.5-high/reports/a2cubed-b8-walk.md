# B8CDD4279DA2: paseo por vacíos con el protón protegido

Tarea `a2cubed-b8-walk`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. IDs propuestos R7210–R7219. En curso.

# Criterios, escritos antes de calcular

**Entrada.** Contenido B8CDD4279DA2 (17 pares extra: 3 e, 6 L, 5 d, 2 Q, 1 u). Campos y conjuntos de `a2cubed-filters` @ e195485e. Solo conjuntos que conservan la Z₃ exacta B + L − 2Y.
**Reparto.** El programa entero exacto es de `local-protected-two`; umbrales de cuerda y fuerzas ocultas, de `local-b8-hidden`. Aquí solo el paseo numérico.
**Avisos ya conocidos** (de esas ramas, no míos): solo una clase de Z₃ (16 caracteres) puede dar masa a todos los pares con seis vevs; con F = 0 término a término un par Q queda sin masa hasta seis vevs; μ está permitido.

**Método.** El de `a2cubed-28-joint`: F = D = 0 en todos los campos neutros invariantes, W hasta grado 8 (tope por memoria), y paseo por las direcciones planas. Unidad de los vevs: 1/√α′ = 1,22·10¹⁸ GeV · g_st, con g_st = 1,12.
**Vacío resuelto:** V < 10⁻²⁴, |v| ≤ 0,3 («casi» hasta 0,4), rango de cargas completo.

**Trece puntos.** Los doce del contenido 28 con los mismos umbrales, más los neutrinos. Medianas sobre sorteos de masas que el paseo no ve.

| punto | pasa si | casi |
|---|---|---|
| 1. F | F = 0 hasta grado 8 | hasta 6 o 7 |
| 2. μ del H_u ligero | ≤ 10¹⁰ GeV | ≤ 10¹² GeV |
| 3. H_u ligero | peso ≥ 0,9 en los H_u con acoplo cúbico Q u H_u | ≥ 0,3 |
| 4. pares de color (5 d, 2 Q, 1 u) | los 8 con masa (> 10⁻¹² en la unidad) | 7 |
| 5. pares e | los 3 | 2 |
| 6. pares L y Higgs extra | los 6 | 5 |
| 7. fuerzas, fallo en 1/α, m_S libre de 2,5 TeV a 10¹² GeV | ≤ 0,5 | ≤ 1,5 |
| 8. protón, dimensión 5 | la Z₃ exacta prohíbe Q Q Q L y u u d e | – |
| 9. protón, dimensión 6 (escalares) y 4 | la Z₃ los prohíbe | – |
| 10. up | rango 3; charm/top ≤ 0,03; up/top ≤ 10⁻³ | rango 3 |
| 11. down | rango 3; bottom/top entre 10⁻³ y 0,1 | rango 3 |
| 12. leptones | rango 3; tau/bottom entre 0,1 y 10 | rango 3 |
| 13. neutrinos | el más pesado entre 0,03 y 0,5 eV y al menos dos con masa | el más pesado ≤ 50 eV |

- En el 28, μ se juzgó por tamaño con el mismo umbral, pero elegido después. Aquí está fijado antes.
- Los puntos 8 y 9 salen gratis por simetría. La comparación con el 28 se da también sin ellos.
- **Neutrinos.** La Z₃ obliga a tres N sin masa de Majorana. La masa es de Dirac: 174 GeV por el valor singular de L H_u N, con los L, H_u y N ligeros después de integrar los pesados. Se da también el orden efectivo, ln y / ln(vev mediano).
  Si no hay ningún término hasta 8 vevs, solo hay una cota superior por orden y el punto queda «abierto».
- **Fuerzas.** Un lazo con el desplazamiento de dos lazos en la búsqueda; comprobación a dos lazos del vacío final. Sin umbrales de cuerda.
- **Respuesta.** «Sí» si pasan los trece; «casi» si ninguno falla y pasan al menos nueve sin contar 8 y 9; si no, «no».
- **Final:** al menos cinco sorteos de W. Se dice cuántos sirven.
- **Estabilidad.** Se da el grado del primer término de W hecho con los vevs encendidos y cuánto se mueven los vevs de grado 7 a 8. Si el primer término tiene grado 9, el vacío es del corte, como en el 28.
- **Si los neutrinos fallan en todos los vacíos:** se prueban los 16 caracteres planos de trialidad bariónica del mismo contenido, con sus 9 singletes netos.
- «No encontrado» no es «imposible».
