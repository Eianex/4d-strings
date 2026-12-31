**Qué se ha construido:** el freno del dilatón de `build-su4` (una fuerza oculta y una constante) llevado a energía cero, con sus masas en fórmulas cerradas, los límites de la subida y la recta entre 1/α y el gravitino para seis grupos.
**Qué predicción o elección cambia:** (1) el freno aguanta, pero lo que sube la energía tiene que ser *neutro* bajo el U(1) anómalo y no puede venir de otra fuerza oculta; (2) con dos copias a la vista se pide una SU(3) oculta, y con una copia SU(5), SU(6) o SO(8); (3) los gauginos salen de 10 a 30 veces más ligeros que los escalares. Si la paridad es exacta el más ligero es estable, y sobra materia.
**Qué es nuevo y qué es comprobación:** conocido, que el freno con un campo de materia aguanta la subida y que el gaugino sale rebajado ([Löwen y Nilles](https://arxiv.org/abs/0802.1137)). Nuevo en este repositorio: las masas exactas con los campos φ y el U(1) anómalo, la regla de neutralidad, el tope de caída, la rebaja que el propio freno fija y la tabla de grupos.
**Elegido y calculado:** *elegidos*, la energía cero (un ajuste a mano), la ventana de 10⁶ a 10⁸ GeV, K sencillo y los factores de orden uno puestos a 1. *Calculados*, masas, desplazamientos, recta y límites. *Números medidos reproducidos: ninguno.*

> **Corrección (build-lift, 31 de diciembre de 2026):** que Z sea neutro bajo el U(1) anómalo es necesario, no suficiente. Tiene que anularse Σ q |F|² en *todos* los U(1) rotos que sientan nuestras partículas. Ver [build-lift](build-lift.md), sección 5.

# build-brake: una fuerza oculta y una constante, hasta un universo de energía cero

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17611 a R17623, solo propuestas. Un autor, un programa, sin lector. Programa: [build_brake.py](../scripts/build_brake.py). Salida: [build_brake.txt](../data/build_brake.txt) y [build_brake.json](../data/build_brake.json). Viene de `build-su4` (rama `build-planefam` @ 102a3e66).

## 1. Una página para el propietario

**Paso 1. El freno.** El dilatón es el campo que decide lo fuertes que son nuestras fuerzas. Una fuerza oculta lo empuja y una constante pequeña lo para. Quedaba parado en un universo de energía *negativa*, que no es el nuestro.

**Paso 2. ¿Está bien sujeto?** Todas las masas se miden con una sola, la del gravitino, que llamo m. El dilatón pesa

  masa del dilatón = (A + n + n/A) × m.

A mide el exponente de la fuerza oculta, de 43 a 55 en la ventana que buscamos. n cuenta cuántos valores encendidos dan masa a la materia oculta. Sale de unas 45 a 65 veces m: *muy bien sujeto*.

**Paso 3. Subir la energía a cero.** Añado un campo nuevo, Z, que aporta energía positiva. El pozo aguanta y casi no se mueve: el dilatón, un 1 % como mucho; los otros tamaños, la mitad de eso.

**Paso 4. Dos condiciones para esa subida.** El pozo es poco hondo: de las 3 unidades que hay que subir, solo 1 es pared. De ahí salen dos reglas:

1. La energía añadida no puede caer deprisa cuando crece el dilatón. *Otra fuerza oculta no sirve*, porque cae unas diez veces más deprisa de lo permitido.
2. Z no puede llevar carga del U(1) anómalo. Con una sola unidad de carga, los escalares se desplazan unas 29 veces m². La mitad se vuelven inestables.

**Paso 5. Las supercompañeras.**

| Partícula | Masa |
|---|---|
| Escalares (squarks, sleptones) | cerca de m |
| Gauginos | de 0,03 a 0,1 veces m |
| Tamaño suelto de la parte oculta | 1,9 veces m |
| Dilatón | de unas 45 a 65 veces m |

**Paso 6. La recta.** Cada grupo oculto da una recta entre 1/α y m. Para que m caiga entre 10⁶ y 10⁸ GeV, *sin ninguna rebaja*:

| Fuerza oculta | 1/α con dos copias a la vista | 1/α con una copia |
|---|---|---|
| SU(3) | **22 a 26** | 11 a 13 |
| SU(4) | 29 a 34 | **14 a 17** |
| SU(5) | 35 a 42 | **18 a 21** |
| SU(6) o SO(8) | 42 a 50 | **21 a 25** |
| E6 | 78 a 95 | 39 a 47 |

*Error: unas 2 unidades arriba o abajo, por los factores de orden uno.*

**Paso 7. Cómo se podría refutar.**

- *Con ondas gravitatorias del Big Bang.* Una inflación demasiado enérgica arranca el freno. Con m de 10⁸ GeV como mucho, la señal r queda por debajo de 10⁻¹². Si alguien mide r = 0,001, este freno cae.
- *Con la materia oscura.* El gaugino más ligero pesaría 30 000 GeV o más. Si es estable, sobra materia: al menos cien veces, y hasta diez millones.

**Veredicto: el freno sobrevive.** Pide una fuerza oculta concreta, un campo Z neutro y que la compañera más ligera pueda desintegrarse. *La energía cero se ha puesto a mano:* hay que ajustar Z con unas 97 cifras. Eso no lo resuelve.

*Confianza: pasos 2 y 4, a mano y comprobado por código en un modelo de juguete con dos campos φ. Pasos 5 a 7, estimación con K sencillo.*

---

## 2. Las masas antes de subir (punto 1; R17611, R17612)

**Punto de partida.** W = W₀ + X, X = B · Π φᵢ^nᵢ · e^(−aS), K = −ln(S + S̄) + Σ|φ|², unidades de Planck. A = 2as, n = Σnᵢ y m = e^(K/2)|W|. En el mínimo, X = −W/A y |φᵢ|² = nᵢ/A.

**Matriz de masas de los fermiones**, dividida por W, con S ya normalizado:

| | S | φⱼ |
|---|---|---|
| **S** | −A | (A + 1) √(nⱼ/A) |
| **φᵢ** | (A + 1) √(nᵢ/A) | δᵢⱼ − (1 + 1/A) √(nᵢnⱼ) |

Se resuelve entera:

| Dirección | Fermión | Escalares, masa² en m² |
|---|---|---|
| **Dilatón** (con un poco de φ) | M = A + n + n/A | M² ± M − 2, siempre positivas |
| Comida por el U(1) anómalo | – | una fase comida y un tamaño a la escala de la cuerda |
| **Cada tamaño relativo de P** | exactamente m | **−2** el tamaño y **0** la fase |
| Campo sin ningún término en W | 0 | −2 y −2 |

- El axión del dilatón va con él: M² + M − 2 y M² − M − 2.
- El −2 no es una inestabilidad ahí: con energía negativa se permite hasta −9/4.
- **¿Queda algo sin masa? Sí:** las fases relativas de los campos de P, si ningún otro U(1) se las come. Su número es (campos de P) − (U(1) independientes que los tocan). W no las ve.
- *Symbolic*, y comprobado: cuatro casos con 50 cifras dan la fórmula.

**La constante no puede ser un solo producto.** Si W₀ fuera un monomio Πψᵢ^kᵢ sin nada más, su ecuación pediría |ψᵢ|² = −kᵢ (1 + 1/A), que es negativo. *W₀ tiene que venir de varios términos que ya cumplen F = 0 y sujetan ψ con más masa que m.* Es lo que proponen [Kappl y otros](https://arxiv.org/abs/0812.2120) (leído el resumen).

## 3. La subida (punto 2; R17613 a R17616)

**La elección honesta más simple:** W → W + fZ, con K = |Z|² − |Z|⁴/L², L = 0,1. Z tiene F distinto de cero y queda pesado. La energía añadida es e^K f², es decir, cae como 1/s. f se elige para dar V = 0.

| A | n | Cambio de S | Cambio de los φ | Gaugino/m | 3/(A + n) | Dilatón, masas/m | Tamaño suelto/m |
|---:|---:|---:|---:|---:|---:|---|---:|
| 22,0 | 3 | +1,05 % | −0,52 % | 0,123 | 0,120 | 21,4 y 23,1 * | 1,87 |
| 31,4 | 3 | +0,53 % | −0,26 % | 0,089 | 0,087 | 30,5 y 32,2 * | 1,91 |
| 31,4 | 9 | +0,37 % | −0,19 % | 0,075 | 0,074 | 37,2 y 38,9 * | 1,92 |
| 39,2 | 3 | +0,34 % | −0,17 % | 0,072 | 0,071 | 38,6 y 40,4 * | 1,93 |

\* *Lectura mía de una lista de autovalores: Z pesa parecido (unas 35 m con L = 0,1) y se mezcla con el dilatón.*

- *Numerical:* mínimo completo con S, dos φ y Z, partes reales y fases. Ninguna masa² negativa.
- **Los tamaños de P se quedan.** Lo que era −2 m² pasa a +3,5 a 3,7 m². Las fases relativas siguen sin masa.
- **Fórmula del gaugino:** 3/(A + n) × m, con un error de 1 a 3 %. Löwen y Nilles ya tenían «rebajado por a»; aquí entra n.

**Por qué es delicado con un solo logaritmo.** Muy lejos, la energía sin subir tiende a −2 m² (s₀/s), no a cero. El fondo está en −3. *La pared mide 1, no 3.* Por eso importa cómo cae la subida:

| a·s | Pared tras subir, en m²M_P² | Caída máxima como s^(−p) | Caída máxima como e^(−c s/s₀)/s |
|---:|---:|---:|---:|
| 11,0 | 0,58 | p = 2,6 | c = 1,5 |
| 15,7 | 0,67 | 3,5 | 2,3 |
| 19,6 | 0,72 | 4,2 | 3,0 |
| 25,0 | 0,76 | 5,1 | 4,0 |

**Otra fuerza oculta no sube este freno.** Si f nace de otra fuerza, f² lleva c = 2 ln(1/f). Como f tiene que ser del tamaño de W₀, c sale entre 40 y 50. El tope, 4. *Heuristic: trata la otra fuerza solo como su energía, sin mezcla en W.*

**La regla de neutralidad.** Si Z lleva carga q_Z, f lleva la opuesta y sigue a los φ. El término D ya no se queda en cero, y cada escalar de carga q recibe

  q × 3 m² × A q_Z / (Σ qᵢ² nᵢ + (Σ qᵢ nᵢ)²/A).

| Subida | Por unidad de carga, calculado | Fórmula |
|---|---:|---:|
| Z neutro | −0,002 a −0,013 m² | 0 |
| **Z con una unidad de carga** | **−28,6 m²** | −28,7 |
| Término explícito 1/s² | +5,4 m² | +5,5 |

- Con Z cargado, los escalares de un signo quedan con masa² negativa, salvo cargas menores de 1/29. *Hace falta Z neutro.*
- **Aviso sobre `hidden-condense` y `dilaton-target`:** probaron subidas a mano con S solo, y su conclusión sobre S se mantiene. Con un U(1) anómalo faltaba este desplazamiento de los escalares, que con 1/s² es 3p Σqᵢnᵢ/(mismo denominador).
- Que el término D puede pesar en los escalares se sabía ([hep-ph/9803432](https://arxiv.org/abs/hep-ph/9803432), leído el resumen). La fórmula de este freno no la he encontrado, pero no he hecho una búsqueda completa.

**¿Puede dar f la propia cuerda?** f/|W₀| = 1,66 a 1,69 en unidades de Planck. En unidades de cuerda es 0,4: *un valor más de 0,37 que la constante*. Si W₀ es un producto de N valores, f tiene N + 1. El tamaño cabe; ninguna cuerda nuestra lo tiene calculado, y el ajuste fino hasta V = 0 queda sin explicar.

## 4. La rebaja no es un número libre (R17617)

`build-su4` da |φᵢ|² = nᵢ/A. Si φᵢ da masa a materia oculta de índice total T, entonces nᵢ = T/C. Pasado a unidades de la cuerda:

  **|φᵢ| = 0,37 × √T.**

*No depende de C ni de 1/α.* Vale si P es lo único que sujeta a φ, con acoplo 1. Es el mismo 0,37 que salió en M67.

- Cada valor de T = 1 rebaja P en 0,37^(1/C).
- Con T = 7 o más en un solo campo, el valor pasa de 1: ya no rebaja, y contar órdenes deja de valer.
- Llamo *inserciones* a la suma de T por el número de valores que dan esa masa. Para una rebaja P hacen falta C × ln(1/P).

| Rebaja P | C = 3 | C = 4 | C = 5 | C = 6 |
|---|---:|---:|---:|---:|
| 10⁻¹ | 7 | 9 | 12 | 14 |
| 10⁻³ | 21 | 28 | 35 | 41 |
| 10⁻⁶ | 41 | 55 | 69 | 83 |

M67 tenía 36 inserciones. *Rebajas de 10⁻⁶ piden mucha materia oculta o masas muy tardías, que es justo lo que tumbó a M66 y M67.*

## 5. La recta y la tabla para el sitio 2 (puntos 3 y 5; R17618, R17619)

*Heuristic: exponente exacto, prefactor 1.* Un factor 3 en el prefactor mueve 1/α de 1 a 2 unidades con dos copias.

**La constante casi no depende del grupo.** Solo cuenta m:

| m | \|W₀\| en unidades de cuerda | Valores de 0,37 | Valores de 0,2 |
|---|---|---:|---:|
| 10⁶ GeV | 0,6 a 2 × 10⁻¹⁰ | 22 a 24 | 14 a 15 |
| 10⁷ GeV | 0,5 a 2 × 10⁻⁹ | 20 a 22 | 12 a 13 |
| 10⁸ GeV | 0,5 a 2 × 10⁻⁸ | 18 a 19 | 11 a 12 |

*(Sin E6, que pide de 4 a 13 veces más.)* **La de M67, 12 valores de 0,37, es 7 × 10⁻⁶: de 400 a 100 000 veces demasiado grande.**

**Quién manda en los gauginos.** En la cuerda y con 1/α = 25, en unidades de m:

| | Árbol | Un lazo | Suma |
|---|---:|---:|---:|
| Bino | 0,055 a 0,069 | +0,021 | 0,08 a 0,09 |
| Wino | 0,055 a 0,069 | +0,003 | 0,06 a 0,07 |
| Gluino | 0,055 a 0,069 | −0,010 | 0,05 a 0,06 |

*Gana el árbol*, de 3 a 20 veces. El lazo supone solo el contenido mínimo. Al bajar a la escala de las supercompañeras, con el árbol solo: bino 0,03, wino 0,05 y gluino 0,09 a 0,10 (con 0,06 de partida). El más ligero queda en 0,03 a 0,1.

**Tabla para el sitio 2**, con 1/α entre 14 y 25 y m entre 10⁶ y 10⁸ GeV:

| Copias a la vista | Fuerza oculta | Rebaja P que admite | Inserciones | Constante | Veredicto |
|---|---|---|---:|---|---|
| **Dos** | **SU(3)** | 1 desde 1/α = 22; en 20, de 10⁻³ a 0,1 | 0 a 21 | 10⁻¹⁰ a 10⁻⁸ | **la primera que hay que buscar** |
| Dos | SU(4) | en 23 a 25, de 10⁻⁴ a 0,05 | 12 a 37 | igual | solo si 1/α es alto y su materia tiene masa pronto |
| Dos | SU(5) | en 25, de 10⁻⁵ a 10⁻³ | 35 a 58 | igual | improbable |
| Dos | SU(6), SO(8), E6 | 10⁻⁴ o menos en 25 | más de 55 | igual | no |
| Una | SU(3) | haría falta más de 1 | – | – | no: m sale por debajo de 2 × 10⁵ GeV |
| Una | SU(4) | 1 en 14 a 17 | 0 a 20 | igual | sí, si 1/α es bajo |
| **Una** | **SU(5)** | 1 en 18 a 21 | 0 a 47 | igual | **sí** |
| **Una** | **SU(6), SO(8)** | 1 en 21 a 25 | 0 a 72 | igual | **sí** |
| Una | E6 | 4 × 10⁻⁴ o menos | más de 90 | – | no |

- **Encaje que llama la atención:** las fuerzas de M65, con dos copias, pedían 1/α de 21,4 a 24,5 (R17477 y siguientes). Es la ventana de una SU(3) oculta *sin rebaja*, 22 a 26.
- SU(6) y SO(8) dan la misma recta: solo cuenta C = 6.

## 6. La prueba (punto 4; R17620 a R17622)

**Prueba 1, ondas gravitatorias primordiales.** Una energía extra V, que caiga como 1/s, borra el mínimo si pasa de 4,3 a 11 m²M_P². Entonces H durante la inflación es, como mucho, de 1,2 a 1,9 veces m.

- Con m ≤ 10⁸ GeV: r ≤ 7 × 10⁻¹³. El límite actual es 0,036 ([2110.00483](https://arxiv.org/abs/2110.00483), leído el resumen).
- Al revés: r = 10⁻³ pide H = 8 × 10¹² GeV, y m de al menos 4 × 10¹² GeV. *Un factor 40 000 fuera de la ventana.* Los factores de orden uno no lo salvan.
- La idea es conocida ([Kallosh y Linde](https://arxiv.org/abs/hep-th/0411011)); aquí van los números de este freno. **Salida:** que durante la inflación la constante fuera otra, mucho mayor.
- *No ver nada no confirma el freno.*

**Prueba 2, el gaugino más ligero.** Pesa de 3 × 10⁴ a 10⁷ GeV.

- ¿Y si fuera un higgsino ligero? El Higgs de 125 GeV con la regla del top pide un reparto entre 1,1 y 1,4 (`build-topbottom`). Con escalares iguales en la cuerda, eso obliga a μ = 1,2 m (para 10⁶ GeV), 1,6 m (10⁷) y 2,2 m (10⁸). *Los higgsinos no son ligeros.* (*Numerical, un lazo.*)
- Con paridad exacta, el gaugino es estable. En el mejor caso, un wino que da toda la materia oscura con unos 2,8 TeV (dato tomado de `core-kills`), sobraría de 10² a 10⁷ veces. Un bino, más.
- **Lo que cambia:** la próxima cuerda no debería proteger el protón con paridad R exacta. Mejor paridad de bariones o de leptones, que dejan desintegrarse al gaugino. **Salida:** un universo que nunca pasara de M/25 *y* sin gravitinos ni tamaños ocultos que se desintegren después.

**Lo que no lo refuta.** Con intensidad de Planck, un campo de masa M se desintegra antes de los primeros núcleos si M pasa de 10⁵ GeV. El dilatón (45 a 65 m) y el tamaño suelto (1,9 m) lo cumplen en toda la ventana. En m = 10⁶ GeV el segundo deja el universo a unos 0,1 a 0,3 GeV: *justo, pero bien.*

**Las fases sin masa.** Su tamaño es de 0,15 a 0,3 M_P. Pueden ser axiones, y sobrar como materia oscura. *Abierto: depende de los U(1) de cada cuerda y de si W₀ las ve.*

## 7. Límites

- K es el sencillo. Con φ de 0,2 a 0,3 M_P, las correcciones pueden ser de decenas por ciento.
- Escalares a masa m: supone que Z no toca a la materia en K. Con ese acoplo (ξ de 1/3) bajarían a la masa de los gauginos.
- La constante es constante. No he resuelto ninguna cuerda que la dé junto con f.
- El caso Z cargado: calculado el mínimo y el término D, no sus masas.
- El juguete tiene dos φ y un U(1). El resultado con más campos es a mano.
- Pared, topes de caída y H: con S solo, los φ y Z ya colocados.
- Prefactores a 1. El de `dilaton_target.py`, de 0,2 a 0,4 para C de 3 a 6, baja 1/α de 1 a 1,5 unidades con dos copias.
- No rompo a sabiendas ninguna de las 32 frases de la ley; no las he repasado.

**Ejecutado:** `build_brake.py all` y `ruff`. Ni pytest ni Lean. *Error propio corregido:* una primera versión daba un tope de caída de p = 1,8, porque confundía el pozo bueno con otro más lejano y más hondo. Ahora se sigue el pozo desde el principio.

**Abierto por mí:** el texto de 0802.1137 (secciones 2 y 3) y partes de hep-th/0411011; resúmenes de los demás.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17611 | One condensate P(φ) exp(-aS) plus a constant: the dilaton multiplet has fermion mass (A + n + n/A) m_3/2 with A = 2as, scalars M² ± M - 2, always positive | symbolic, simplest K; numerical in four cases |
| R17612 | In that vacuum every relative size of the fields of P has fermion mass m_3/2 and scalar masses² -2 and 0; the relative phases stay massless unless another U(1) eats them; W0 cannot be a lone monomial | symbolic |
| R17613 | Lifted to zero energy by a neutral field Z the vacuum stays: S moves 0.3 to 1.1 per cent, the sizes half of that, the relative size gets 1.9 m_3/2 | numerical, toy with two φ |
| R17614 | The tree gaugino mass after that lift is 3/(A + n) m_3/2 within 3 per cent, 0.055 to 0.069 for m_3/2 of 1e6 to 1e8 GeV | numerical, simplest K |
| R17615 | With K = -ln(S + S*) the wall is one third of the depth: a lift falling faster than s^-2.6 to s^-5.1 or exp(-1.5 s/s0) to exp(-4 s/s0) never reaches zero energy, so a second hidden force cannot be the lift | numerical for the bound; heuristic for the consequence |
| R17616 | A lifting field with charge q_Z under the anomalous U(1) shifts scalar masses² by 3 A q q_Z / (Σ q_i² n_i + (Σ q_i n_i)²/A) m_3/2², about 29 per unit: it must be neutral | symbolic; numerical in one case |
| R17617 | A field held only by the condensate that feeds hidden matter of index T has size 0.37 √T in string units, whatever the group and 1/alpha | symbolic given K and unit coupling |
| R17618 | Without rebate m_3/2 of 1e6 to 1e8 GeV asks 1/alpha 22-26 for hidden SU(3) with two visible copies, and 14-17, 18-21, 21-25 for SU(4), SU(5), SU(6)/SO(8) with one | heuristic, order one factors |
| R17619 | The constant asked is 1e-10 to 1e-8 in string units for SU(3) to SO(8), 18 to 24 values of 0.37; the order-12 constant of M67 is too large by 4e2 to 1e5 | heuristic |
| R17620 | The brake stands an inflation scale of at most 1.2 to 1.9 m_3/2; with m_3/2 below 1e8 GeV the tensor ratio is below 1e-12 | numerical, known argument |
| R17621 | With universal scalars the measured Higgs mass and the one-top rule ask mu of 1.2 to 2.2 m_3/2, so the lightest partner is a gaugino at 0.03 to 0.1 m_3/2 | numerical, one loop |
| R17622 | With exact matter parity that gaugino overcloses by 1e2 to 1e7 at best unless the universe stayed colder than its mass over 25 | heuristic |
| R17623 | Filter for the next string: hidden SU(3) with two copies, SU(5), SU(6) or SO(8) with one; a neutral lifting field; no exact matter parity | judgement |

R17624 a R17630 quedan libres.

**Mapa:** «Una fuerza y una constante»: *vivo*, aguanta la subida con un campo neutro. «Subir la energía con otra fuerza oculta»: *descartado en este freno* (heuristic). M65, M66 y M67: sin cambio.

## 9. Siguiente paso

Uno, para el sitio 2: **buscar entre los contenidos de dos copias ya guardados una SU(3) oculta sin materia ligera, y mirar en ella si hay un singlete neutro bajo el U(1) anómalo con un término lineal de un valor más que la constante.** Son cargas; no hace falta buscar ningún vacío. Si no hay singlete neutro, este freno no tiene quien lo suba en esa cuerda.
