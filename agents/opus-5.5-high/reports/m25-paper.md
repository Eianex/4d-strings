# m25-paper: en M25 un solo Higgs no obliga a dejar el charm a la altura del top. Hay vacíos que lo evitan, pero fallan en otras cosas

> **Nota (integración 49, 29 de diciembre de 2026).** M25 queda **descartada** por las fuerzas (R9932: fallan por 10,6). Lo que dice este informe sobre el Higgs y el top sigue en pie.

> **Nota (integración 45, 28 de diciembre de 2026).** Registrado como R9620 a R9627. Repetidas las 7 pruebas dirigidas, que incluyen los dos vacíos a 80 cifras: pasan. **El vacío 2 no cuenta como prueba reservada:** se construyó después de ver fallar el vacío 1, y su nota llegó a la rama después de los resultados. «Vacío» quiere decir aquí F = 0 con términos de tres y cuatro campos y D = 0; desde siete campos está abierto.

Línea opus-5.5-high (Opus 5.6), 28 de diciembre de 2026. IDs R9620–R9629, solo propuestas (R9630–R9639 libres). Rama `opus-5.5-high/m25-paper`. Sitio 4. Un autor, sin revisar. Continúa [asym-planes-2.md](asym-planes-2.md). M25 = A5⁴D4 c 45.

| Afirmación | Impuesto | Deducido | Contraejemplo que la tumbaría, y si se buscó |
|---|---|---|---|
| «Un solo par de Higgs o top separado, nunca los dos» **es falso** en M25 | cuerda M25, F = 0 con términos de 3 y 4 campos, D = 0 con todos los generadores ocultos | dos vacíos explícitos con **un solo** par ligero, H_u ligero solo de los puntos y F = 0 para cualquier coeficiente | un término de 3 o 4 campos olvidado. Buscado: están los 84 de la cuerda, y la invariancia se comprueba generador a generador |
| La búsqueda anterior no lo vio porque ponía cada vev en copias sueltas | lo mismo | basta con permitir vevs paralelos repartidos en dos copias | un vacío con copias sueltas. Buscado: 480 casos con un par ligero (ψ y φ en una copia), ninguno resuelve |
| **El charm no se separa por potencias**: P tiene la misma carga que h D E v | Q y u solo de planos, P con masa | la parte de P en el Higgs ligero es del mismo orden que el top | un vacío con esa fuente a cero. **Encontrado**: β₀ = 0 (vacío 2) |
| Con esa única fuente, m_u = 0 y **tan θ₂₃ (arriba) = √(m_c/m_t)** | vevs pequeños, primer orden | sí, exacto en ese límite | otra fuente del mismo orden. Miradas por el movimiento derecho para el término de α y β; el de G se anula en estos vacíos |
| Ninguno de los dos vacíos es nuestro mundo | — | dos parejas de d ligeras, sin paridad de materia, top demasiado ligero | un vacío de M25 con paridad exacta. Buscado solo en dos familias pequeñas: no |

D = 4, el punto E6, la supersimetría y «color y fuerza débil simples» están puestos en todo el informe.

## 1. Resultado

1. **No es un teorema.** He construido a mano un vacío con un solo par de Higgs y un top de rango uno. El conflicto que veíamos era de la búsqueda, no de la cuerda.
2. **Sí hay una relación forzosa, y es otra.** En M25 el operador del top y el Higgs de planos P llevan la misma carga. Por eso el Higgs ligero arrastra siempre un trozo de P del mismo orden que el top, salvo que una componente de un vev sea cero.
3. **Primer número calculable:** m_c/m_t depende de un solo cociente de amplitudes κ, que no está calculado, y de direcciones de vevs. Lo que sale sin κ es una relación: el giro del quark de arriba vale √(m_c/m_t) ≈ 0,057, frente a V_cb = 0,041. Falta la parte de los quarks de abajo.
4. **Los vacíos encontrados no sirven como nuestro mundo.** Dejan dos parejas de tripletes d sin masa hasta cinco vevs, y nada distingue el leptón del Higgs.

## 2. La cuerda, escrita entera

Fuera del SU(4) que confina, el grupo oculto es SU(4)' × SU(3) × SU(2)_A × SU(2)_B × U(1)⁸. Los 59 neutros de M25 son 20 multipletes, cada uno en tres copias. Sin los que llevan SU(4)':

- planos: F (3, 2_A), S (3̄), D (2_A);
- puntos de clase 1: T (3̄), N₁ (2_B), v, E (2_A), G (2_A), φ;
- clase 2: N₂ (2_B), Z (2_A), M (2_B), γ, β;
- clase 0: α, R (3̄, 2_B).

Los términos de 3 y 4 campos son (ε antisimétrico, C el tensor de cuatro campos):

- W₃ = ε F S D + ε γ N₂ M + ε v E G
- W₄ = C(S T M R) + C(F Z N₁ R) + C(F E N₂ R) + C(D v Z α), más cuatro términos con dos o tres campos de SU(4)', que no cuentan si esos están apagados.

**Dobletes.** H_d: a (clase 1), b (clase 0, doblete de 2_A), c (clase 2). H_u: P (planos), h' (clase 2), h (clase 1). La matriz de 12 × 9 es

W = ε a h φ + ε c h' β + C(P; a α β) + C(P; b G γ) + C(D; b h γ) + C(F; b T h').

**Top.** Q u P con ε, sin vevs. Q u h (D·E) v con el tensor de seis campos. *Todo sale de las cargas de la cuerda; los tensores son los de R9541 a R9544.* Las 68 paridades del informe anterior se reparten en tres formas de matriz.

## 3. ¿Está forzado? No

**Condiciones.** El H_u ligero debe ser h puro, en la copia 0:

- φ paralelo a h (o cero), por ε a h φ;
- γ₀ = 0 si D está en la copia 0, por C(D; b h γ);
- E y v paralelos, en las copias 1 y 2, por F_G = ε v E = 0. Así el top tiene rango uno;
- α solo en la copia 0, por F_Z.

**Por qué fallaba con copias sueltas.** Si γ está en una sola copia, la parte de Higgs de la matriz tiene rango 4 de 6 como máximo: quedan dos pares. γ necesita dos copias. Entonces F = 0 pide que N₂ y M sean **paralelos** a γ, y la búsqueda anterior no permitía eso.

**Vacío 1.** Encendidos: F, S, D, Z, T, α, φ en la copia 0; E, G, v paralelos en las copias 1 y 2; γ, N₂, M paralelos en 1 y 2; R en las tres copias; β en las tres.

| | vacío 1 | vacío 2 |
|---|---|---|
| diferencia | β en las tres copias | β₀ = 0; T en las tres copias y R con cinco componentes |
| F, 3 y 4 campos, coeficientes al azar | cero (10⁻¹⁷) | cero (10⁻¹⁷) |
| D, todos los generadores salvo SU(4)', que no actúa | cero; ΣD²/2 = 10⁻¹⁶⁴ en 80 cifras | cero; 10⁻¹⁶⁴ |
| rango de los 9 dobletes H_u | 8 | 8 |
| grupo oculto que queda | SU(4)' × U(1) | SU(4)' |
| simetría discreta | ninguna | ninguna |

*Numérico, con F = 0 por estructura.* No es la configuración mínima: no lo he demostrado. Usa 16 y 18 tipos de estado.

**Más allá de cuatro campos.** Ninguna regla prohíbe una derivada de W con seis vevs y seis o nueve con siete. No he comprobado si se absorben moviendo un poco el vacío. Quedan 24 y 19 neutros sin masa a este orden.

## 4. Lo que sí es forzoso

**Enunciado.** Sea una cuerda de esta clase en la que Q y u solo vienen de los planos y se acoplan a P con ε. Si otro Higgs h da masa al top con unos vevs X, entonces h X tiene la misma carga que P. Todo término de masa Y H_d P tiene entonces por cargas un compañero Y H_d (h X). Al dar masa a P, el Higgs ligero queda con P ≈ −κ h X: **mismo orden que el top**.

*Demostración: Q u P y Q u h X son neutros, y Q y u son los mismos campos.* *Simbólico para las cargas.* Que el coeficiente no sea cero depende del movimiento derecho y no se deduce de aquí.

**En M25.** X = D E v. La regla derecha deja solo a_x h₀ D₀ E_x v_x α₀ β₀, con x = 0, 1, 2. Por tanto, con G pequeño:

- P₁ ≈ −κ E₁v₁ β₀/β₂ y P₂ ≈ −κ E₂v₂ β₀/β₁, por D₀, y P₀ ≈ 0;
- top: T = D₀(E₁v₂ + E₂v₁).

La matriz de arriba es [[T, p₂, −p₁], [−p₂, 0, 0], [p₁, 0, 0]]. Tiene un valor cero, y los otros dos cumplen T = m_t − m_c y p² = m_c m_t. De ahí **tan θ = √(m_c/m_t)**, sin κ ni tamaños.

Con κ = 1, elegido y no calculado:

| vevs | β₀ | m_c/m_t | tan θ | √(m_c/m_t) | m_u/m_t |
|---|---|---|---|---|---|
| unos 0,1 | 0,1 | 0,095 | 0,27 | 0,31 | 0,022 |
| unos 0,1 | 0,03 | 0,025 | 0,10 | 0,16 | 0,014 |
| unos 0,001 | 0,1 | 0,074 | 0,271 | 0,271 | 3·10⁻⁶ |
| cualquiera | 0 | 0 a este orden | 0 | 0 | 0 |

La relación vale con vevs pequeños. Con vevs de 0,1, m_u sale mil veces mayor que el medido.

**Qué sería elegido.** β₀ es una dirección libre. Ajustarla para dar m_c/m_t = 0,0033 es un número elegido contra uno reproducido. V_cb no se obtiene hasta tener los quarks de abajo.

## 5. Observables reservados

La lista se subió en el commit c604d46c, antes de calcular ninguna masa. El vacío se cambió dos veces:

- El primero de la búsqueda fallaba D = 0 con los generadores que no conmutan. Lo sustituí por el vacío 1 antes de calcular nada.
- El vacío 2 se construyó **después** de ver fallar O1. Su nota se escribió antes de calcular, pero la subida falló y salió después. No cuenta como prueba reservada.

| | vacío 1 | vacío 2 (posterior) |
|---|---|---|
| O1. m_c/m_t suprimido por potencias | **falla**: orden cero | pasa: cero hasta nueve vevs en el acoplo directo; en realidad, demasiado pequeño |
| O2. relación de V_cb con m_c/m_t | compatible: 0,057 arriba frente a 0,041; falta la parte de abajo | sin contenido |
| O3. m_u distinto de m_c | pasa solo con vevs pequeños | los dos cero |
| O4. ningún triplete d ligero con uno o dos vevs | **falla**: quedan dos | **falla**: quedan dos |
| O5. masa del par de Higgs ligero | permitida desde cinco vevs | permitida desde seis vevs |

**Otros fallos.**

- **Sin paridad de materia.** Q d L y L L e están permitidos con un vev, y los cuatro dobletes de tipo H_d que quedan ligeros tienen la misma carga. En el vacío 1 un U(1) sin romper actúa como número bariónico y protege el protón, pero deja un fotón de más. En el vacío 2 nada lo protege: u d d está permitido con un vev si entra el d extra, y con cinco si no.
- **Top demasiado ligero.** Su acoplo es el producto de tres vevs: 0,002 en los dos vacíos, por el coeficiente de seis campos, no calculado. Hace falta algo como 0,5. *Estimación.*

## 6. La clase: hipótesis y lo que queda fuera

**Hipótesis de la sección 4:** giro derecho de un tercio en los tres planos, punto E6, color y fuerza débil en el mismo A_n, terna (Q, u, H_u) de planos, **y u solo de los planos**. M20, M21 y M25 lo cumplen.

Queda fuera:

- cuerdas con otros u en los puntos (a 17): el u ligero no es de planos y el argumento de cargas no se aplica;
- cuerdas con la terna (Q, d, doblete) (a 23): vale el mismo argumento para los quarks de abajo si d es solo de planos;
- otros puntos derechos, como A2³: no mirados;
- mezclas del mismo tamaño en los términos cinéticos. La parte de P no cambia, porque sale de una ecuación holomorfa; las normas sí;
- supersimetría rota y correcciones de lazo.

## 7. ¿Se permiten dos o tres pares de Higgs ligeros?

En principio sí; con este patrón, difícilmente.

- Escudero, Muñoz y Teixeira estudian modelos supersimétricos con tres familias de Higgs. Con su elección de acoplos la cota más fuerte viene de Δm_K y pide un espectro del orden de 10 TeV ([hep-ph/0512046](https://arxiv.org/abs/hep-ph/0512046), conclusiones). Con otros acoplos basta un espectro más ligero ([hep-ph/0512301](https://arxiv.org/abs/hep-ph/0512301), resumen).
- Aquí P se acopla con fuerza uno a Q₁u₂ − Q₂u₁. Al intercambiar P₀ sale el operador (c̄_R u_L)(c̄_L u_R). Isidori, Nir y Perez dan para él Λ > 6,2·10³ TeV con coeficiente uno ([arXiv:1002.0900](https://arxiv.org/abs/1002.0900), tabla I).

**Lectura:** un segundo par con parte grande de P₀ no puede estar cerca del TeV. Uno solo de los puntos, que se acople casi solo al top, no está excluido por esto. *Argumento físico, sin ajuste.* No he mirado qué parte de P llevan los pares de los 32 casos anteriores.

## 8. Veredicto

La clase **no está cerrada por demostración**. El motivo que la cerraba, «un Higgs o un top», cae. Lo que queda en contra de M25 es distinto:

1. El top es de tercer orden en los vevs. Eso es de la cuerda y no del vacío.
2. La masa del charm no baja por potencias. Hay que elegir β₀, o que κ sea pequeño.
3. Los vacíos hallados dejan dos d ligeros y ninguna paridad.

El único número por calcular es **κ**: el cociente entre la amplitud de siete campos a h D E v α β y las de cuatro y seis campos. Predicción declarada antes de calcularlo: con κ de tamaño uno, m_c/m_t sale entre 0,02 y 0,12 en esta familia, con vevs de 0,1 y β₀ entre 0,03 y 1. Hace falta |κ β₀| pequeño para llegar a 0,0033.

## 9. Límites

- Los tensores de cuatro campos son exactos. El de seis se conoce salvo un coeficiente. Del de siete solo sé qué copias permite la regla derecha; que valga lo mismo en las copias 1 y 2 está supuesto.
- F = 0 comprobado hasta cuatro campos. Desde siete campos, abierto.
- «Un solo par ligero» es a uno y dos vevs. Los demás pares no son todos pesados al mismo nivel: el menor está en 5·10⁻⁴ y 1,5·10⁻⁴ en unidades de cuerda.
- No he calculado las masas de los quarks de abajo ni de los leptones, ni las fuerzas en estos vacíos.
- SU(4)' queda sin romper y sus estados sin masa.
- Paridad exacta: probé una familia sin SU(4)' y otra que rompe SU(4)' con K. Ninguna tiene D = 0. No es una exclusión.

## 10. Títulos propuestos para el registro

| ID | título | estado |
|---|---|---|
| R9620 | M25: complete cubic and quartic superpotential in multiplets of SU(4)' x SU(3) x SU(2)_A x SU(2)_B, and the 12 x 9 doublet matrix up to two vevs | numerical |
| R9621 | M25 has vacua with F = 0 (three- and four-field terms, any coefficients), D = 0 for all hidden generators and exactly one light Higgs pair whose H_u is a pure point state; the dichotomy suggested by R9555 and R9556 is false | numerical |
| R9622 | With every vev outside the top and Higgs couplings in single copies, none of the 480 rank-five choices in the 16 parity sets with two Higgs kinds has a vacuum: the obstruction came from the ansatz | numerical |
| R9623 | If Q and u come only from the planes, any other up coupling Q u h X has [hX] = [P], so by charges the light H_u carries a P part of the order of the top coupling | symbolic |
| R9624 | M25: the right-moving rule allows the source of that part only for a_x h_0 D_0 E_x v_x al_0 be_0; it vanishes for be_0 = 0 | numerical |
| R9625 | M25, leading order in small vevs: m_u = 0 and tan(theta_23, up) = sqrt(m_c/m_t), independent of the unknown amplitude ratio kappa | symbolic |
| R9626 | The vacua of R9621 leave two d pairs massless through five vevs, allow QdL and LLe with one vev and have no matter parity | numerical |
| R9627 | M25: the separated top coupling is a product of three vevs, about 0.002 times an uncomputed coefficient at vevs of 0.1 | heuristic |

R9628 a R9639 quedan libres. R9556 sigue siendo cierto dentro de sus copias sueltas; hay que añadirle el alcance.

## 11. Mapa

- M25: **en reserva** (antes abierto). Cae el conflicto Higgs–top; quedan en contra el top de tercer orden, dos d ligeros y la falta de paridad.
- Clase `asym-planes`: **abierto**, sin candidato.

## 12. Siguiente paso exacto

Calcular κ no salva el top de tercer orden. Lo útil es una pregunta previa y corta: ¿puede M25 tener D, E y v de tamaño cercano a uno con la serie bajo control? D E v no es una dirección plana por sí sola; ε v E G sí. Si no puede, M25 se descarta por el top sin calcular nada más. Si puede, κ y la paridad exacta con SU(4)' roto.

## 13. Cómo repetirlo

En `agents/opus-5.5-high/scripts`, con `PYTHONPATH=../../../src:.`:

```
python m25_paper_model.py                  # guarda la cuerda, 12 s
python m25_paper_search.py                 # sección 3, copias sueltas, 2 min
python m25_paper_vacuum.py                 # vacío 1
python m25_paper_exact.py                  # D = 0 en 80 cifras
python m25_paper_masses.py                 # sección 4
python m25_paper_orders.py ../data/m25_paper_orders.json
pytest -c /dev/null --rootdir . m25_paper_test.py
```

Ejecutado: todo lo anterior (7 pruebas) y `ruff check` de la carpeta. No ejecuté la batería completa ni Lean.
