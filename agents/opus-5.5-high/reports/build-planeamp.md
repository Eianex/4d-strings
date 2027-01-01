# build-planeamp: el choque de dos familias que son dos planos

**Qué se ha construido:** la fórmula del choque de dos familias cuando cada familia es un plano girado, con fuerzas, gravedad y torre juntas, y la lista de lo que puede pasar y lo que no en la cuerda 12.
**Qué cambia:** que las familias sean planos obliga a que exista una partícula nueva, un *escalar con color*, en los planos 1 y 2. Une dos quarks y, en las tres cuerdas miradas, también un quark y un leptón: puede desintegrar el protón. Debe pesar más de unos 3·10¹⁵ GeV.
**Nuevo y comprobación:** nuevo, el escalar obligado, el número de familia por plano y la primera diferencia entre familias, que vale exactamente una unidad de g²/M₁². Comprobación: cocientes, residuos y dos límites de la fórmula, y las cargas de las cuerdas 11, 12 y 13.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18580 a R18590, solo propuestas. Un autor, sin lector; nivel árbol. La sección A, escrita a mano antes de calcular, queda al final sin tocar.

## Para el propietario, por pasos

**Paso 1. La idea.** En estas 75 cuerdas hay tres familias porque hay tres planos ocultos que giran. La familia 1 es «el plano 1», la 2 «el plano 2» y la 3 «el plano 3». La pregunta era si eso se nota al hacer chocar dos familias, frente a tener tres copias iguales.

**Paso 2. A baja energía no se nota.** El fotón, el gluón y el gravitón no ven el plano. Dos familias distintas se atraen y se repelen igual que dos iguales. La gravedad tampoco distingue.

**Paso 3. Cada plano lleva su cuenta.** En un choque de cuatro partículas, lo que entra de cada plano sale de ese plano. Si entran una partícula del plano 1 y otra del 2, salen una del 1 y otra del 2. La cuenta es la misma para quarks y para electrones.

**Paso 4. Lo que eso prohíbe.** Con esa cuenta, a primer orden el muon no pasa a electrón más luz, ni a tres electrones. Tampoco se mezclan solos un mesón neutro y su antimesón. La excepción es un intercambio cruzado: un quark pasa del plano 2 al 1 y un leptón pasa del 1 al 2 a la vez. Solo lo hacen los estados pesados.

**Paso 5. Lo que eso obliga.** Aquí está la sorpresa. El top recibe su masa porque Q del plano 1, u del plano 2 y el Higgs del plano 3 encajan. La misma regla hace encajar Q del 1, Q del 3 y *otra* partícula, del plano 2. Esa partícula no es un Higgs: lleva color. Sale sin masa a primer orden, igual que el Higgs, y se acopla con la misma fuerza que él al top.

**Paso 6. El protón.** Esa partícula también une un quark con un electrón o un muon. Entonces dos quarks pueden convertirse en un antiquark y un antileptón, y el protón se desintegra. El caso más directo es protón → kaón neutro + antimuon. El límite medido es de 3,6·10³³ años. Para respetarlo, la partícula debe pesar más de unos 3·10¹⁵ GeV: unas 450 veces menos que el primer escalón de la cuerda. *No es imposible, pero hay que calcular su masa.*

**Paso 7. La primera diferencia entre familias.** Existe. Es un pequeño choque directo que vale +½ si las dos partículas son del mismo plano y −½ si son de planos distintos, en unidades de g²/M₁². La diferencia es siempre 1. M₁ es unos 10¹⁸ GeV, así que no se puede ver. *Es una estructura, no una prueba.*

**Qué decisión permite.** En estas 75 cuerdas ya no basta mirar las fuerzas y el top: hay que pedir que los dos escalares con color pesen bastante y que el Higgs siga ligero, siendo hermanos en la misma construcción.

## 1. La tabla

Cuerda 12. Q₁ es el doblete de quarks del plano 1, etc. «Nivel L» quiere decir que lo más ligero que se intercambia pesa M² = L·M₁². `numerical` para las cargas; fórmula R17108.

| proceso | qué pasa |
|---|---|
| Qᵢ Qⱼ → Qᵢ Qⱼ, y con u, e | fuerzas y gravitón sin masa, igual para todo i, j |
| Q₁ u₂ᶜ → Q₂ u₁ᶜ | Higgs del plano 3, sin masa |
| Q₁ Q₃ → ū₃ ē₁ y ū₁ ē₃ | **escalar con color del plano 2, sin masa** |
| Q₂ Q₃ → ū₃ ē₂ y ū₂ ē₃ | **escalar con color del plano 1, sin masa** |
| e₁ u₃ᶜ ↔ e₃ u₁ᶜ, e₂ u₃ᶜ ↔ e₃ u₂ᶜ | los mismos escalares |
| Q₁ e₂ ↔ Q₂ e₁, e₁ u₂ᶜ ↔ e₂ u₁ᶜ | solo la torre, desde L = 1 |
| Q₁ Q₂ → ū ē | no aparece |
| Q₁Q̄₂ Q₁Q̄₂; lo mismo con u | prohibido a árbol, por la cuenta de plano |
| Q₁Q̄₂ con d d̄ del cajón 4 | prohibido: d no tiene plano |
| μ → eγ, μ → 3e, con e del cajón 0 | prohibido |
| QQQL, uᶜuᶜdᶜeᶜ | prohibido: 0 productos entre todos los campos ordinarios |
| uᶜdᶜ → Q̄L̄ | no aparece: el giro lo deja, las cargas de la izquierda no |

*Cuidado:* la prohibición es para estados de un plano. Los quarks d observados son mezcla de los del cajón 4, y esa mezcla no está calculada. Los campos que tomen valor en el vacío y lleven plano también pueden romper la cuenta. `heuristic`

**Los gemelos 1 y 2.** Misma carga izquierda, así que M(1,2) ÷ M(1,1) = u ÷ s a toda energía, salvo signo: −0,432432 en los dos lados para x = 0,37, y = −0,21. La suma M(1,1) + M(1,2) + cruzada da 0. Son dos direcciones de una misma simetría exacta: nada a este orden dice cuál es el charm y cuál el top. `symbolic` y `numerical`

## 2. El escalar con color es obligado

**Enunciado.** Un solo generador; Q₁ y Q₃ del cajón 0, en planos no gemelos; color de nivel 1. Entonces existe un escalar sin masa a árbol, triplete de color, sin fuerza débil, carga ±1/3, en el plano que falta, con acoplo Q₁Q₃T. Lo mismo para Q₂ y Q₃.

**Prueba.** Sea ℓ = P₁·P₃ con el mismo color y la misma componente débil.
1. Por localidad, ℓ − r es entero, y r = −1. Luego ℓ es entero.
2. Los planos 1 y 3 giran distinto; para sobrevivir a la operación, P₁ y P₃ deben tener fase distinta. Son distintas y de norma 2: ℓ ≤ 1.
3. Se cambian color y componente débil de Q₃. El producto baja en 1 por cada cambio: P₁·P₃′ = ℓ − 2.
4. El estado que forman tiene a la derecha q₁ + q₃ = −e₂, un escalar sin masa, y a la izquierda norma 4 + 2(ℓ − 2) = 2ℓ. Una norma no es negativa: ℓ ≥ 0.
5. ℓ = 0 daría P = 0, pero ese estado lleva color. Queda **ℓ = 1**, norma 2, sin masa.
6. El producto de dos estados que sobreviven sobrevive, y su coeficiente no es cero. ∎ `symbolic`

Entre gemelos, ℓ = 2 y el mismo producto da norma 4: ahí el escalar no existe sin masa. Por eso hay dos, no tres.

**Alcance.** Las 75 cuerdas con nuestras fuerzas solas tienen sus Q, u, e en el cajón 0 y cumplen las hipótesis. Comprobado en las cargas de 11, 12 y 13. Que el mismo escalar se acople además a u₃e₁ y u₁e₃ está visto en esas tres; *no lo he demostrado para las 75.*

**Acoplo.** El residuo en s = 0 es, en módulo, el de una fuerza con producto de cargas 1: λ = g, como el del top. `symbolic`

**El protón.** Top y charm salen de Q₁u₂ y Q₂u₁; el u ligero es el del plano 3. En Q₁Q₃ → ū₃ē₁ aparecen dos u ligeros y el compañero «abajo» de un quark pesado. Si es el del charm, es casi todo s: p → K⁰ + antileptón, casi sin ángulo que lo frene. Si es el del top, frena un factor de unas centésimas; también cambia si el leptón e₁ es el tau.

Estimación: Γ ≈ α² m_p⁵ ÷ M_T⁴, con α = 1/41. El límite publicado para p → μ⁺K⁰ es 3,6·10³³ años (arXiv:2208.13188, resumen abierto). Sale M_T ≳ 2,9·10¹⁵ GeV, es decir M₁ ÷ 460 con M₁ = 1,35·10¹⁸. La fórmula es dimensional: fiable a un factor de unas pocas unidades en M_T. `heuristic`

Si solo quedara la torre, con M₁: unos 10⁴⁴ años. No se vería.

## 3. La primera corrección que distingue familias

A baja energía quito los intercambios sin masa: la fuerza ℓ/y, el gravitón escrito −(s − u)/2t y, donde los hay, los polos en s y en u. Lo que queda es una constante, la misma en los tres ángulos probados:

| ℓ | mismo plano | planos distintos | diferencia |
|---|---|---|---|
| 2 | 1 | ½ | ½ |
| 1 | ½ | −½ | 1 |
| 0 | ½ | −½ | 1 |
| −1 | ½ | −½ | 1 |

Con ℓ = 2 y el mismo plano hay dos gravitones, uno por canal, y cada uno aporta su ½. Con ℓ = 2 y planos distintos (gemelos) queda +½. `numerical` a cinco cifras; unidad: g²/M₁² por ⟨13⟩[24].

*Convenio:* repartir un polo entre s/t y u/t mueve todas las constantes a la vez, no las diferencias entre filas de igual ℓ.

Las parejas (1,1) y (1,3) difieren, pues, en un término de dimensión seis, no más tarde. Tamaño a 10⁴ GeV: (10⁴ ÷ 10¹⁸)² = 10⁻²⁸. Invisible.

## 4. Gravedad y torre

- Nivel sin masa: nada cambia. El residuo del canal t es idéntico para mismo plano y planos distintos, en las cuatro ℓ. `numerical`
- Nivel L = 1: residuo(mismo) ÷ residuo(distinto) = x ÷ (1 + x). En x = 0,3 da 0,2308 en los dos casos comprobados (0,1785/0,7735 y 0,0315/0,1365). `numerical`
- Los dos residuos tienen el mismo término de grado más alto, así que *el espín cuatro trata igual a las familias*; la diferencia empieza en espín tres. `symbolic`
- Cuenta: tres corrientes de plano, acopladas con δᵢⱼ − ½. Una suma es universal; quedan **dos estados de espín tres y dos de espín dos** que distinguen planos. Tres copias iguales no los acoplarían distinto. Cuenta a mano, sin separar el residuo por espines. `heuristic`
- Límites: a ángulo fijo log|M| cae en línea recta con la energía al cuadrado (−5,2; −12,6; −26,3; −52,7 para 5, 10, 20, 40), sin crecer como en la gravedad de partículas. Con t fijo = −0,3 la potencia sale 0,409 y 0,413, frente a 0,4. `numerical`

## 5. Correcciones a la sección A

- **A6, QQ → ūᶜēᶜ.** Yo esperaba solo la torre en los procesos que cambian de plano. Falso aquí: hay un polo *sin masa*, el escalar con color. A5 dice bien que ninguna *fuerza* sin masa cambia de familia, pero los escalares sí lo hacen.
- **A3** habla de una simetría U(3). Vale como enunciado sobre la fórmula con la misma P. En estas cuerdas solo los planos 1 y 2 tienen la misma P: queda U(2).
- **A6, uᶜdᶜ → Q̄L̄:** las cargas izquierdas lo excluyen en la cuerda 12.
- **A7 y A8:** se mantienen. Matiz a A8: lo no universal de la *torre* es invisible; el escalar con color no es de la torre.

## 6. Límites

Árbol, sin valores en el vacío. Una cuerda con la tabla entera; tres con los escalares. Elegido de antemano: cuatro dimensiones, el giro (7,1,2)/6 y nuestras fuerzas. No he calculado la masa a un lazo de los escalares con color, ni su signo. No he calculado la mezcla de los d. La cuerda 12 sigue con top y charm iguales y las fuerzas desviadas 6,1.

Frase de las 32 que rompe: la supersimetría en el espacio-tiempo.

## 7. Títulos propuestos

- **R18580** Q, u, e del cajón 0 llevan un número de familia por plano, común y conservado a árbol. `symbolic`
- **R18581** El intercambio sin masa de fuerzas y gravitón no depende del plano. `symbolic`
- **R18582** Entre planos gemelos, M(1,2) ÷ M(1,1) = u ÷ s a toda energía. `symbolic`
- **R18583** Con un generador, dos familias Q en planos no gemelos obligan a un triplete escalar sin masa a árbol con acoplo QQT. `symbolic`
- **R18584** En las cuerdas 11, 12 y 13 ese triplete se acopla también a u₃e₁ y u₁e₃. `numerical`
- **R18585** Su acoplo es g, el del top. `symbolic`
- **R18586** p → K⁰ + antileptón pide M_T ≳ 3·10¹⁵ GeV si el doblete es el del charm. `heuristic`
- **R18587** Cuerda 12: ningún producto de cuatro zurdos ordinarios; ni QQQL ni uᶜuᶜdᶜeᶜ. `numerical`
- **R18588** Para ℓ ≤ 1, el término de contacto es +½ en el mismo plano y −½ en planos distintos, en g²/M₁². `numerical`
- **R18589** En L = 1 el cociente de residuos es x ÷ (1 + x). `numerical`
- **R18590** Dos estados de espín tres y dos de espín dos distinguen los planos en L = 1. `heuristic`

## 8. Siguiente paso exacto

Calcular a un lazo la masa de los dos tripletes T₁, T₂ y la del Higgs H₃ en la cuerda 12, en la misma cuenta: signo y cociente M_T ÷ M_H. Si los tres salen iguales, estas 75 cuerdas tienen el problema del protón junto al del Higgs ligero.

## 9. Líneas para el mapa

- Familias = planos: cuenta de familia por plano, conservada a árbol.
- Precio: dos escalares con color sin masa a árbol, obligados. Deben pesar ≳ 3·10¹⁵ GeV.
- Diferencia entre familias: una unidad de g²/M₁². Invisible.

## 10. Archivos

`scripts/build_planeamp.py` (órdenes `amp`, `table`, `scalars`), `data/build_planeamp.txt`. Las órdenes `table` y `scalars` usan `build_onebest.py`, `build_oneturn.py` y la lista de cuerdas de la rama build-excess.

## A. A mano, antes de contar

**Punto de partida.** La fórmula de cuatro fermiones sin masa es la de build-amp (R17108). No la rehago. Con x, y, w = α′/4 por s, t, u y x + y + w = 0:

    M = C ⟨13⟩[24] π · Γ(1+l₁₃−x) Γ(1+l₁₂−y) Γ(1+l₁₄−w) ÷ [Γ(x−r₁₃) Γ(y−r₁₂) Γ(w−r₁₄)]

1 y 3 son zurdos; 2 y 4, antizurdos. l son productos de cargas izquierdas; r sale de las cargas derechas.

**A1. La carga de plano.** Un fermión zurdo del cajón 0 en el plano i lleva a la derecha qᵢ = eᵢ − (½,½,½): para el plano 1, (½,−½,−½). Entonces qᵢ·qⱼ = ¾ si i = j, y −¼ si no. `symbolic`

**A2. Choque elástico de familias i y j** (A Ā B B̄), con ℓ = P_A·P_B: l₁₂ = −2, l₁₃ = ℓ, l₁₄ = −ℓ, r₁₂ = −1 siempre, y

- i = j: r₁₃ = 0, r₁₄ = −1;
- i ≠ j: r₁₃ = −1, r₁₄ = 0.

*El plano no entra en el canal t.* Por eso el polo sin masa, fuerzas y gravitón juntos, es el mismo para toda pareja de planos: solo depende de ℓ.

**A3. Gemelos.** Q₁ y Q₂ tienen la misma P (ℓ = 2). Dividiendo las dos fórmulas,

    M(1,2) ÷ M(1,1) = w ÷ x = u ÷ s       exacto, a toda energía

salvo signo. Es justo el cociente que da una teoría de campos sin cuerda entre partículas distintas e iguales. Más fuerte: M(1,1) es la suma de M(1,2) y su cruzada, porque y + w = −x. *Las familias gemelas se portan como tres direcciones de una simetría U(3) exacta a árbol.* Esa simetría es la rotación de los tres planos entre sí: un trozo de la simetría de Lorentz de diez dimensiones.

**A4. Qué se conserva.** Cuatro fermiones no necesitan cambio de imagen: la suma de q es cero en cada plano. Para dos zurdos i, j que salen como k, l:

    {i, j} = {k, l}.

*Cada plano tiene un número de familia, común a Q, u y e.* Con más patas, todas del cajón 0, también: un cambio de imagen mueve una unidad en un plano junto con ∂X, y ∂X solo se compensa con su conjugado, en el mismo plano. Los d y L del cajón 4 llevan (−1,−1,−1)/6: *no tienen plano.*

**A5. Nivel del primer polo en un canal.** Los polos de arriba que no mata el denominador empiezan en

    L = 1 + máx(l, r),   M² = L · M₁².

Con l = r = −1 o menor hay intercambio sin masa. Si r sube a 0 porque el plano cambia, el primer polo está en L = 1: **ninguna fuerza sin masa cambia de familia.** Solo la torre.

**A6. Espero, entonces.**

| proceso | a mano |
|---|---|
| mezcla Q₁Q̄₂ Q₁Q̄₂ | prohibido: 2e₁ ≠ 2e₂ |
| Q₁Q̄₂ con d d̄ del cajón 4 | prohibido |
| μ → e γ, μ → 3e con e del cajón 0 | prohibido |
| Q₁Q̄₂ → e₁ē₂ | permitido solo por la torre, si los e₁, e₂ son gemelos |
| cuatro zurdos: QQQL, uᶜuᶜdᶜeᶜ | prohibido: cada uno suma −½ en los planos, y cuatro dan −2 |
| QQ → ūᶜēᶜ | el plano lo permite; deciden las P |
| uᶜdᶜ → Q̄L̄ | el plano lo permite si uᶜ y Q son del mismo plano; deciden las P |

**A7. Gravedad.** Los estados pesados neutros del primer nivel llevan a la derecha las tres corrientes de plano, una por plano. Acoplan a una familia j con δᵢⱼ − ½. La suma de las tres trata igual a todas; *las otras dos combinaciones distinguen planos.* Espero dos estados de espín tres y dos de espín dos, hechos solo de índices de espacio-tiempo a la izquierda, que no ven igual a las tres familias. A nivel sin masa, nada.

**A8. Qué no espero.** Nada visible: todo lo no universal va con 1/M₁², y M₁ es del orden de 10¹⁸ GeV.
