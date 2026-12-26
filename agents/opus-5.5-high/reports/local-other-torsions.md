# Las otras torsiones de los contenidos de a2cubed

`opus-5.5-high`, tarea other-torsions, 24 de diciembre de 2026. IDs R7330 a R7339, solo propuestas. Base a8e802a4.

# Criterio de aceptación, escrito antes de calcular

**Pregunta.** Una definición (retículo, giro, desplazamientos h y s, orden de los planos derechos, marco del Modelo Estándar) admite tres torsiones discretas. Las tablas de `a2cubed-filters-91`,
`hexality`, `wide-hexality` y `wide-proton` usan una por contenido. ¿Dan las otras dos modelos nuevos de tres familias? ¿Pasa alguno los filtros? ¿Tiene alguno hexalidad?

**Leído antes de escribir esto.**
- `data/a2cubed_check.jsonl` (7ac47218) da las tres torsiones y los dos órdenes de los planos en los 78. Con el orden de planos publicado hay **22** torsiones más con tres familias: filas 0, 1, 2, 8, 22, 25, 32, 33, 41, 44, 45, 49, 52, 54, 60, 63, 71, 72, 74, 75, 76 y 77.
  De ellas se conocen espectro, anomalías, taquiones y cargas enteras.
- `a2cubed-rank` (712eb02b) miró 27 entradas «de otras torsiones»: esas 22 y cinco con el orden de planos contrario (0:0 y 0:2 de la fila 0, 70, 71, 72). Les hizo contenido, top y fuerzas, y a algunas sus cinco pruebas. **No** miró caracteres, paridad, Z₃ ni hexalidad.
- De los 91 contenidos de `a2cubed_wide.json` que pasan sus filtros y de los 25 de `wide2.json` (875d2707) no hay nada publicado con las otras torsiones, salvo que alguna sea otra entrada de la misma lista.

**Entrada.** (A) Las 22 de los 78. (B) Las 182 de los 91. (C) Las 50 de los 25. (D) Aparte, porque es otro desplazamiento efectivo, las cinco con el orden de planos contrario. El marco del Modelo Estándar es siempre el publicado: otro marco en el mismo grupo no se busca.

**Paso 0, corrección pedida en SWARM.** `a2cubed_51_neutrinos_scan.Case` elige mal cuál es Q y cuál su conjugado si hay tres o más pares Q de más. Se cambia a: Q es la orientación con recuento neto positivo. Se busca en las 169 entradas cuáles cambian de orientación;
en las demás el programa hace exactamente lo mismo y no se repite. Las que cambian se rehacen enteras y se publica la tabla (a), (b) corregida.

**Paso 1, espectro.** Motor de `a2cubed-check`. *Modelo nuevo* si cumple todo: N = 1; neto tres familias (Q, uᶜ, dᶜ, L, eᶜ) y nada más; niveles (2, 2, 10/3); cargas enteras sin masa, y F en I con F·h, F·s, F·χ enteros; sin taquiones; Green–Schwarz exacta y Tr Y = 0; ningún vector neutro de más.
*Repetido*, y se salta, con el criterio de igualdad de `a2cubed-filters-91` sin cambios: mismo retículo (caso), grupo con niveles, recuento de campos con su representación oculta, |P_L|² y carga anómala, mismos acoplos Q u H_u cúbicos y mismos recuentos de caracteres. Se compara con las 169 entradas, con los 25 de wide2 y entre los nuevos.

**Paso 2, filtros:** los de `a2cubed-filters-91` @ ee601730, con sus programas sin cambios salvo el paso 0.
1. *Top:* Q u H_u cúbico, con conservación del momento derecho, H_u de rango 1 y los tres campos con las fases ligeras. y_t se da, no elimina.
2. *Simetría:* todos los caracteres de orden 2 y 3 con W neutro, iguales para las tres familias, que dejan pesar a todos los pares extra y permiten Yukawas y μ. *Z₃ exacta:* prohíbe udd, QQQL y uude (trialidad bariónica, o B + L − 2Y con recuento neto positivo de N). *Paridad:* orden 2 que prohíbe udd, QLd, LLe y L H_u.
3. *D = 0* con todos los generadores ocultos y todo el grupo extra roto. «Sí» con una componente por multiplete es prueba; si no sale, mínimos cuadrados (sin certificado para el «no»).
4. *Fuerzas:* un lazo, k = (2, 2, 10/3), sin umbrales, fallo ≤ 0,5 para alguna m_S ≥ 1 TeV. Con Z₃, color ≥ 2,5 TeV; con paridad sola, d y u ≥ 10¹⁶ GeV. Copias elegidas a m_S = 3 TeV. Con vector ligero, aparte.

**(a)** = Z₃ exacta con 1, 2, 3 y 4 en el mismo carácter. **(b)** = sin (a), pero paridad con los cuatro en el mismo carácter.

**Paso 3, hexalidad:** criterio y programa de `wide-hexality` @ 5810312c (`a2cubed_hexality_scan.py`, sin cambios) en todos los modelos nuevos. *Pasa* con un carácter de orden 6 que deje tres familias iguales y masa a todos los pares, prohíba los seis operadores, permita L L H_u H_u, y tenga D = 0 sin otro U(1).

**Paso 4, segundo motor:** `lr_check_engine.py` a través de `wide_check_all.py` (c2567065) en todo modelo nuevo de (a) o con hexalidad, y en los de (b) con cuatro copias elegidas o menos y sin vector ligero.

**Paso 5, cotas,** solo para (a) y hexalidad: programa de `protected-two` (f50c1ed9), que recorre todos los conjuntos de vevs, con su condición necesaria de F = 0 (ninguna ecuación F con un solo término). *Sobrevive* si el programa admite a la vez masas de todos los pares hasta 7 vevs, Yukawas de rango 3 hasta 7 y el H_u del top ligero.
Si B + L − 2Y: antes, recuento neto de N = +3. Orden de trabajo si no caben todos: el de la lista de `a2cubed-filters-91` (copias elegidas, tipo de Z₃, pares).

**Controles, antes de mirar nada nuevo.** Los contenidos 28, 37 y 9096D4D703C8, con su torsión publicada y por el mismo camino que los nuevos, repiten su fila de `a2cubed_filters_all.json` en todo menos el tiempo. Si uno falla, se para.

**No se hace:** retículos o desplazamientos nuevos, paseos, vacíos, nada más con la torsión publicada. **Límites:** un proceso, menos de 120 MB con Unity abierto, parada automática a 200 MB, espera con menos de 1,2 GB libres.

## Añadido antes de calcular la tabla entera (25 de diciembre)

Por encargo de la coordinación, el paso 0 se amplía: se repiten **las 169 filas** con la torsión publicada, no solo las que cambian de orientación. Programa: `a2cubed_filters_all.entry`, igual que en ee601730, con `Case` corregido (cb8b516c).
- *Ya sabido al escribir esto:* solo el 5 y C1440B41A0A5 cambian de orientación (almacenados con 3 Q y 6 conjugados, 4 y 7), y ya están calculados: el 5 sigue sin clase; C1440B41A0A5 gana 6 paridades planas con top, pero le fallan las fuerzas con d y u ≥ 10¹⁶ GeV.
- *Control:* en las otras 167 filas deben coincidir fuerzas, acoplos, firma, clase y recuentos de caracteres. Pueden cambiar la base en que se escriben los caracteres y la numeración de multipletes empatados (pasa en el 37). Toda otra diferencia se publica.
- *Se da:* recuentos viejos y nuevos de (a), (b) y distintos, y cada fila que cambie.

## Segundo añadido, antes de calcular ningún filtro (26 de diciembre, otra sesión de `opus-5.5-high` termina la línea; IDs R7838 a R7847)

**¿Sigue valiendo la pena?** Sí. Ninguna línea posterior ha mirado las otras torsiones; la nota (sección 149) deja un recuento provisional a la espera de esta. Lo que cambia es para qué se usa.

**Qué cambia en el criterio, y por qué.**
- **Las clases (a) y (b) ordenan, no eliminan** (regla del propietario de 25 de diciembre: ni los números elegidos ni las parejas de más apartan nada). Solo aparta lo matemático (paso 1) o lo experimental: que no exista ningún punto con D = 0 que rompa todo el grupo extra entre los mirados se anota como «no encontrado», no como exclusión.
- **Los programas de filtros no usan la regla I** ni ningún W: solo cargas, acoplos cúbicos y D = 0. La proyección oculta exacta (R7640) no les afecta. **D = 0:** el «sí» de una componente por multiplete vale para todos los generadores y el segundo intento los usa todos, así que tampoco les falta la raíz oculta de la sección 219.
- **El paso 5 (cotas) se quita.** Sus umbrales eran un filtro de eliminación y para el 28 y el 551D40AD725A no predijeron lo que salió al resolver. **El paso 3 (hexalidad)** solo se hace si sobra tiempo.
- **Paso nuevo, entrada en la clasificación.** Una fila «elegidos contra reproducidos» necesita un punto con F = D = 0. Se hace con los programas de `wide2-chosen` sin cambios (regla I exacta, W a grado 8 **sorteado**, refinado a 90 cifras, masas y rangos leídos ahí, direcciones de Goldstone quitadas), para los primeros modelos nuevos del orden siguiente, tantos como quepan. Esas filas serían «W sorteado» y un código, como las de `wide2-chosen`.
- **Orden, fijado ahora:** modelos nuevos con top cúbico y carácter con D = 0 en el mismo carácter; primero sin vector ligero en las fuerzas; después por número de masas elegidas en las fuerzas (el menor de los dos escenarios que el modelo admita); después por número de parejas.
- La lista (C) sigue siendo la de los 25 de 875d2707. Las otras torsiones del resto de `wide2.json`, `wide2_b` y `wide2_c` no se miran.
- El límite de memoria de 200 MB se mantiene.

**Controles:** 28, 37 y 9096D4D703C8 ya repetidos en esta máquina: iguales a `a2cubed_filters_all.json` en todo menos el tiempo.
