**Qué se ha construido:** la cuerda publicada de 5 − 2 familias con mi regla de cargas dentro de sus acoplos, D = 0 y F = 0, y la matriz de los up en sus puntos con un Higgs ligero. También sus reglas de selección completas, deducidas de las tablas del artículo.
**Qué elección cambia:** el intercambio de tres copias se cierra como segundo origen del top. Con D = F = 0, un Higgs ligero y ningún triplete de color ligero salen cero valores grandes o dos iguales. Un top solo aparece siempre con un triplete sin masa. El sitio pasa a la tercera operación de orden tres.
**Qué es nuevo y qué es comprobación:** nuevo aquí, el enlace entre top único y triplete ligero, y que con N solo F = 0 obliga a dos pares de dobletes y dos de tripletes. Comprobación: las reglas reproducen todos los acoplos publicados. El cierre es una búsqueda acotada con ordenador, no una demostración.

# build-five2: ¿da un solo top la cuerda de 5 − 2 familias?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17467 a R17476, solo propuestas. Un autor, sin lector, nivel árbol, con supersimetría. Programas: [reglas](../scripts/build_five2_rules.py) (1 s), [términos y masas](../scripts/build_five2_masses.py) (10 s), [un punto](../scripts/build_five2.py) (3 s), [recuento](../scripts/build_five2_more.py) (15 a 50 s). Salidas: [build_five2.txt](../data/build_five2.txt).

w es un tercio de vuelta: w = e^(2πi/3), con 1 + w + w² = 0.

## 1. La página corta

**Paso 1. Las piezas.** Hay cinco copias de la familia y dos opuestas. Cada copia lleva una etiqueta del intercambio: una lleva 0, dos llevan 1 y dos llevan 2. Las opuestas se emparejan con dos combinaciones de copias y las hacen pesadas. Quedan 5 − 2 = 3.

**Paso 2. La regla de las masas.** Un up pesa si Q, u y Higgs llevan las tres etiquetas distintas y está encendido S, el campo que nace del intercambio:

  masa = (carga del de etiqueta 0) + w × (carga del de etiqueta 1) + w² × (carga del de etiqueta 2)

Cada Higgs ve por eso *dos* casillas, que son la misma con Q y u cambiados de sitio. Un top solo pide que una de las dos se anule.

**Paso 3. El Higgs también paga.** Los campos que rompen E6 son N y ν, las dos piezas neutras de la familia. Dan masa a los Higgs con la misma regla. Para que uno quede ligero hay dos salidas:

1. colocar los N y los ν de las distintas copias de modo que se compensen;
2. girar S hasta que la suma con w y w² dé cero.

**Paso 4. La primera salida arrastra al triplete.** El triplete de color es el compañero del Higgs dentro de E6. La compensación entre copias no distingue uno de otro: si el Higgs queda sin masa, casi siempre queda también un triplete. *Un triplete ligero desintegra el protón demasiado deprisa.*

**Paso 5. La segunda salida iguala los dos up.** Un ejemplo con cuentas: el Higgs lleva la etiqueta 0 y lo tocan un N de etiqueta 1 y un ν de etiqueta 2. Pedir que no reciba masa de ninguno fija S. En esa dirección la carga de Q es cero, y las dos casillas valen 1 − w² y 1 − w. Miden lo mismo: charm = top.

**Paso 6. El recuento, con D = 0 y F = 0.**

| Qué se pide | Valores grandes de los up |
|---|---|
| un Higgs ligero | dos en 34 de 36 puntos; el segundo va de 0,42 a 1 veces el primero; en 33 de esos 34 hay tripletes ligeros |
| un Higgs ligero y un solo up | se consigue (7 puntos), los siete con un triplete ligero |
| Higgs ligero y tripletes pesados | cero (5 puntos) o dos iguales (1 punto) |
| las tres cosas a la vez | nada en 60 intentos |

**Paso 7. La excepción que casi funciona.** Sin pedir D = 0 aparece una dirección con todo: un Higgs ligero, tripletes pesados y un solo up. Las cargas de Q, u y Higgs son 1, w y w², justo el tercio de vuelta. Pero exige que la opuesta encendida apunte solo a N, con ν encendido en las copias. Entonces nada equilibra a ν, y D = 0 lo apaga. *La dirección buena existe en los acoplos y no existe como vacío.*

**Veredicto.** El intercambio de tres copias no explica un top solo en esta cuerda: *la condición que deja ligero al Higgs trae un triplete ligero o dos up iguales.*

## 2. Lo leído y lo deducido

**Leído** (hep-ph/9705202 y hep-th/9704113): campos, cargas, y los acoplos

- χ0 (χ++ χ−− + χ+− χ−+) S
- χ̃+ χ̃− (χ++ χ−− + χ+− χ−+)
- U0 (U++ U−− + U+− U−+)
- (χ++³ U−− + χ+−³ U−+ + χ−+³ U+− + χ−−³ U++) S²
- χ0³ U0 D+ D− S² y (χ̃+³ Ũ− + χ̃−³ Ũ+) D+ D− S

cada uno multiplicado por series en S³.

**Deducido aquí:**

- *Etiquetas.* χ0 lleva 0, χ+± lleva 1, χ−± lleva 2. Sale de la carga derecha del primer plano: e1, e3 y e2 (R17467, `symbolic`).
- *Reglas exactas.* En un término de n campos los cambios de cuadro son n − 3, todos del mismo signo, y H dice cuántos caen en cada plano. Con las raíces de la tabla IV salen permitidos todos los términos publicados y prohibidos los que el artículo excluye. También sale que los dos últimos necesitan D+ D− (R17468, `symbolic`; dice qué términos pueden existir, no su tamaño).
- *Fases.* El primer acoplo entra con la regla R17460. El segundo no lleva S a primer orden, así que no lleva fase. Tiene dos contracciones de E6 que pesan aquí; su cociente no está calculado y lo dejo libre (0,6, y 1,5 como control).

## 3. N solo: dos pares de cada

Encendidos: S en cualquier dirección, N en las cinco copias, su opuesto en χ̃− y Ũ+.

- D = 0: |N0|² = |Ñ|² ÷ 3, |Ũ+|² = |Ñ|² ÷ 3, y el mismo peso en las dos cargas ±1.
- F = 0: N++ N−− + N+− N−+ = 0.
- Hay solución exacta para cualquier razón r entre las etiquetas 2 y 1. Comprobado a 60 cifras: V < 10^−120, a cero dentro del redondeo.

**Resultado (R17469, `symbolic` con comprobación `numerical`).** La matriz de 6 × 6 de los dobletes tiene siempre rango cuatro, y la de los tripletes también, para cualquier dirección de S.

La cuenta es corta. Un estado sin masa tiene cuatro números libres: χ0, la opuesta, y un múltiplo de N en cada una de las etiquetas 1 y 2. Quedan dos ecuaciones. 4 − 2 = 2. *F = 0 es lo que permite esos múltiplos.* El artículo encuentra rango cuatro para los dobletes en un caso particular; aquí vale para toda dirección y también para los tripletes.

La dirección especial de build-swap3 está incluida: dos dobletes y dos tripletes sin masa. *Además, con N solo sobra una fuerza U(1).* Hace falta ν.

## 4. N y ν

Ahora el doblete de Higgs se mezcla con los leptones. La matriz es de 7 filas (cinco Hu y dos de las opuestas) por 11 columnas (cinco Hd, cinco L y una opuesta). Sin pedir nada, no queda ningún Hu ligero en los tres ejemplos calculados.

Pido F = 0 de los términos publicados, D = 0 para el SU(2) que mezcla N con ν y para las cuatro U(1) que actúan, y un Hu ligero. Los puntos salen de arranques al azar y mínimos cuadrados. Cuento los up en las cuatro familias que deja el primer par, el de χ̃+. El segundo par es más ligero y sus combinaciones no están calculadas; con una combinación genérica siguen quedando dos valores.

| Búsqueda | Arranques | Con solución | Resultado |
|---|---|---|---|
| Higgs ligero, D = 0 | 40 | 36 | dos up en 34, cero en 2 |
| y un solo up | 26 | 7 | 7 de 7 con un triplete ligero |
| y tripletes ≥ 0,1 | 16 | 6 | cero up en 5; dos iguales en 1, con dos Hu ligeros |
| un up y triplete pesado | 30 + 30 | 0 | ninguno, con los dos cocientes de contracciones |
| un up y triplete pesado, sin D = 0 | 40 | 2 | la misma dirección las dos veces |

Todo ello R17470 a R17472, `numerical`, búsqueda acotada.

**Por qué cae la última (R17473, `symbolic`).** En ese punto la opuesta es (Ñ, 0) y las copias llevan ν. Un giro complejo del SU(2) que mezcla N y ν, compensado con la otra U(1) de E6, deja fijos S, N y Ñ y encoge todos los ν a la vez. Por eso la suma de cuadrados baja sin parar hasta ν = 0, y no hay punto con D = 0 y ν encendido.

**Los dos iguales (R17474, `symbolic`).** Hu con etiqueta 0, tocado por N de etiqueta 1 y ν de etiqueta 2:

- Hu + w N + w² Hd = 0, con N + Hu + Hd = 0, da N = w Hu.
- Hu + w² ν + w L = 0, con ν + Hu + L = 0, da L = w Hu.
- De ahí Q = 0 y u = −Hu. Las casillas son 1 − w² y 1 − w, las dos de tamaño √3.

Si N y ν llevan la misma etiqueta, las casillas guardan la razón 1 a √7 = 0,378. *Ninguna de las dos direcciones da un top solo.* Esta parte vale para cualquier cuerda con la regla del intercambio; el enlace con el triplete lo he visto solo en esta.

## 5. Lo que pedía el encargo y no he calculado

- **Bottom y tau.** No calculados en los puntos con ν: allí Hd y los L se mezclan y hay que elegir cuál es el Higgs. No he llegado porque el up ya decide.
- **Fuerza oculta y dilatón.** Solo hay un SU(2) oculto (`literature`: condensa hacia 10^13 GeV). Una sola fuerza que condensa no fija el dilatón por sí sola: haría falta otro ingrediente.

## 6. Límites

1. La ausencia de un top solo con triplete pesado es una búsqueda, no un teorema. Puede haber una solución aislada que los 60 arranques no vieran.
2. Los puntos con ν cumplen D = F = 0 con suma de cuadrados menor que unas 10^−20 en doble precisión. No los he refinado a 10^−50. Solo la solución con N sola es exacta.
3. F = 0 se pide a los términos publicados. Las reglas permiten términos más largos: el primero que empuja el valle tiene nueve campos (Ũ+ χ0 χ+− χ−+ χ̃−³ S²). Pueden mover el punto y dar masas pequeñas a los tripletes ligeros, y también al Higgs.
4. Las casillas suponen el mismo peso cinético para todos los campos. Los rangos no dependen de eso; las razones sí.
5. No he mirado el protón término a término ni otras cuerdas.

## 7. Títulos propuestos para el registro

- R17467 (`symbolic`): Exchange labels of the 27s in the published 5 - 2 string: 0 for x0, 1 for x+, 2 for x-
- R17468 (`symbolic`): Exact picture-change count from tables III and IV reproduces every published superpotential term
- R17469 (`symbolic`): With N alone, F = 0 forces two massless doublet pairs and two massless triplet pairs for every direction of S
- R17470 (`numerical`): With N, nu, D = F = 0 and one light Hu, 34 of 36 points have two large up values
- R17471 (`numerical`): In the published 5 - 2 string every point found with a single large up value and D = F = 0 has a light triplet (7 of 7)
- R17472 (`numerical`): With D = F = 0, one light Hu and heavy triplets, no point with a single up value in 60 starts
- R17473 (`symbolic`): The direction Q, u, Hu = 1, w, w^2 with heavy triplets needs an opposite along N only, which D = 0 forbids with nu on
- R17474 (`symbolic`): Keeping a label-0 Higgs massless against N and nu of different labels makes the two up entries equal
- R17475 (`heuristic`): The exchange of three copies is closed as origin of a single top; valid for this string, not proved for the class
- R17476: sin usar

## 8. Siguiente paso exacto

Dejar esta vía. Llevar el sitio 4 a la tercera operación de orden tres, con dos fuerzas ocultas limpias. Lo que sirve de aquí es una prueba barata para cualquier candidata: *calcular a la vez la masa del Higgs y la de su triplete antes de contar los tops.*

## 9. Referencias abiertas

- Z. Kakushadze, G. Shiu, S.-H. H. Tye, Y. Vtorov-Karevsky, hep-ph/9705202 (entero).
- Z. Kakushadze, G. Shiu, S.-H. H. Tye, hep-th/9704113 (sección VI y tablas III a VI).
