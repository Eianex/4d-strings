**Decisión en 4D que cambia: el color no quita la pareja 18 + 6. La quitan los choques de gravitones, si se añaden dos premisas: lazo completo y tirón igual de todo giro. Con ellas, el paso 1 por choques deja solo 24 + 24, 24 + 12 y 12 + 12. No sale gratis.**

- **Eslabón de la ley:** paso 1, por qué los lados son de 24 y de 12.
- **Impuesto:** cuerda cerrada y débil, unión en un punto, un lazo con solo bosones y fermiones en la superficie, y que la gravedad tire del giro igual en toda la cuerda.
- **Deducido:** si los dos lados cuestan menos de 1 y sus costes suman 1, cada mitad del gravitón gira el doble de lo que cuesta. En 18 + 6 eso lleva a dos cuentas que no coinciden: 6 y 1.
- **Seguir o cerrar:** con uniones de tres cuerdas y color, 18 + 6 **sobrevive**. Cae al añadir choques de cuatro cuerdas y un lazo completo. *Con esas premisas dichas, se cierra.* Antes de tocar la ley hace falta un lector hostil de la sección 3.

# core-onecharge: ¿puede el mundo ser de 18 + 6?

> **Nota del 31 de diciembre de 2026, integración 93.** Registrado como R15040 a R15049. Programa repetido, misma salida. *Entra como heurístico, por debajo de lo propuesto, todo lo que cuelga de «la gravedad tira igual de todo giro» o del lazo completo (R15040, R15041, R15043 a R15045 y R15049):* [core-partner](core-partner.md), segundo lector de la misma línea, ha confirmado las normas 6 y 1 y ha cerrado un hueco (un campo a medias entre los dos lados, sección 2). W pide el lazo completo; el gravitón solo no la da. *Propone además un camino que no necesita este choque* (R15082, heurístico, sin segundo lector). La ley no lo usa.

## Una página para el propietario

**La pregunta.** Tras los choques, el lazo y la luz, quedaba viva una pareja de lados además de las nuestras: sitio 18 y sitio 6, con costes 3/4 y 1/4. ¿La quita el color?

**Respuesta corta.** *El color, no. La gravedad, sí, con dos premisas más.*

**Paso 1. Cuánto gira cada mitad del gravitón.** La gravedad tira de cualquier giro con la misma fuerza. Eso obliga a una regla sencilla:

> giro de una mitad = 2 × su coste

| Lados | Mitad izquierda | Mitad derecha | Total |
|---|---:|---:|---:|
| 12 + 12 | 2 × 1/2 = 1 | 2 × 1/2 = 1 | 2 |
| 18 + 6 | 2 × 3/4 = 3/2 | 2 × 1/4 = 1/2 | 2 |

**Paso 2. Aparece un compañero.** Cerrar la cuerda después de una vuelta entera es como no hacer nada. La cuerda así cerrada es, por tanto, otra vibración permitida. Su giro es la *resta*:

- en 12 + 12: 1 − 1 = **0**;
- en 18 + 6: 3/2 − 1/2 = **1**. Lo llamo W.

**Paso 3. Dos gravitones chocan** y forman la primera vibración pesada. Tiene que girar en bloque, con giro 4. Las probabilidades de cada orientación van entonces como 1, 8, 28, 56, 70. *El tirón de la gravedad ya da bien el 1 y el 8.* Para llegar al 28 y al 56, la unión necesita piezas nuevas de dos clases. En 18 + 6:

> 28 = 12 + primera + segunda
> 56 = 2 × primera + 6 × segunda

Solución: primera = 10, **segunda = 6**.

**Paso 4. Chocan un gravitón y W.** Ahora el giro es 3 y las probabilidades van como 1, 6, 15, 20, 15, 6, 1. *El tirón da bien el 1 y el 6 de un extremo.* El del otro extremo lo pone solo la segunda pieza:

> 1 = 1 × segunda, luego **segunda = 1**

**Paso 5. No puede valer 6 y 1 a la vez.** *18 + 6 cae.* En 12 + 12, los dos choques piden lo mismo: 6 y 6.

**¿Y el color?** *El color vive bien en 18 + 6.* Sus portadores caben con el giro a medias, y también con todo el giro en el lado de 18. «Si la carga está en un lado, el giro va en el otro» no sale. Sin los pasos 2 a 4, 18 + 6 seguiría vivo.

**Qué cuesta quitarlo.** Dos frases sobre la cuerda: *que su lazo sea completo* (paso 2) y *que la gravedad tire igual de todo giro, también en cuerdas pesadas* (paso 1).

**Qué queda del paso 1.** 24 + 24, 24 + 12 y 12 + 12. La de 6 + 6 la quita el color que vemos. No explica el 4 ni el 1/6.

**Confianza.** *Las cuentas de los choques, comprobadas con código exacto; que no haya más piezas, demostrado a mano con hipótesis. Un autor, sin revisar.* No digo que sea nuevo.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15040 a R15049, solo propuestas. Programa: [core_onecharge.py](../scripts/core_onecharge.py), menos de un segundo, exacto. Salida: [core_onecharge.txt](../data/core_onecharge.txt). Lee, sin fusionar, [core-loop12](https://github.com/Eianex/4d-strings/blob/49b085df569128609bc553747fe0542322d3f265/agents/opus-5.5-high/reports/core-loop12.md). Las secciones 2 y 3 se hicieron antes de ver [core-lightspin](https://github.com/Eianex/4d-strings/blob/c2285782/agents/opus-5.5-high/reports/core-lightspin.md) (R15020 a R15027); después lo he leído y uso sus formas corregidas de core-joining.

**Notación.** a, b = costes izquierdo y derecho; aquí 0 < a, b < 1 y a + b = 1. S = giro propio, suma de una corriente izquierda y otra derecha (R14521). G^± = gravitón = U^± Ū^±; U^± tiene peso a y giro propio ±σ, Ū^± peso b y giro ±σ̄, con σ + σ̄ = 2. x, 1 − x = longitudes de las dos cuerdas que se unen; y = x(1 − x). O = operador de la unión, de peso total 6 − 3(a + b) = 3.

## 1. ¿Es la carga una corriente de un solo lado?

1. **Se parte en dos.** En un interior compacto y positivo, la carga conservada es j₀ + j̄₀, y cada parte se conserva sola (R14520). Para un grupo simple, j tiene nivel κ y j̄ nivel κ̄.
2. **En el lado de 6 no hay sitio.** Quitando 2 posiciones y el campo de giro quedan 3. SU(3) de nivel κ̄ ocupa 8κ̄/(κ̄ + 3), y cabe solo κ̄ = 1. Allí hasta el triplete pesa 1/3 > 1/4. *Un portador sin masa es neutro en ese lado:* su carga de color viene entera del lado de 18.
3. **En el lado de 18 sí cabe** (R15047):

| Fuerza | Giro propio (izq., der.) | Peso libre para la adjunta | Nivel mínimo | Ocupa, de 15 |
|---|---|---:|---:|---:|
| color | (1/2, 1/2) | 2/3 | 2 | 16/5 |
| color | (1, 0) | 5/12 | 5 | 5 |
| débil | (1/2, 1/2) | 2/3 | 2 | 3/2 |
| débil | (1, 0) | 5/12 | 3 | 9/5 |

*A nivel 1 no existe la adjunta como campo aparte, pero otros niveles valen.* **El peso no mata 18 + 6.**

4. **Tampoco el tirón blando.** Que la unión lleve j^a χ^a, con χ^a la parte izquierda del portador, basta para que el portador tire de la carga j^a. El peso total cuadra: (a + 1) + (b + 1) = 3. El giro del portador puede ir a medias.

5. **Todos los repartos (R15047).** Con u + v = 1, 2(u − v) entero y v ≤ 1/2 (core-lightspin, sección 3), el resto del portador puede pesar 3/4 − u²/3 a la izquierda:

| (u, v) | Libre a la izquierda | ¿Color? |
|---|---:|---|
| (1/2, 1/2) | 2/3 | sí, nivel 2 o más |
| (3/4, 1/4) | 9/16 | sí, nivel 3 o más; *no es local con el gravitón* si es bosón: u − v = 1/2 |
| **(1, 0)** | 5/12 | **sí, nivel 5 o más** |
| (5/4, −1/4) | 11/48 | sí por peso, nivel 11 o más, ocupa 44/7; no local, como antes |
| (3/2, −1/2) | 0 | no: es W, y es neutro |

**Veredicto de la pregunta literal: la frase no se demuestra, y con tres cuerdas y el color 18 + 6 sobrevive.** (1, 0) pone carga y giro en el *mismo* lado, justo lo contrario de lo que se quería probar. Lo que sigue no usa el color.

## 2. Cada mitad del gravitón gira el doble de lo que cuesta (R15040)

Hipótesis: O = ∂X ∂̄X V V̄ + otros términos, con V V̄ la pareja de G, como en core-joining; el tirón blando de la gravedad sobre el *giro propio* es el mismo para todos los estados.

1. Cerca de G, el producto G · VV̄ vale 1 + z I + z̄ Ī + …, con I, Ī corrientes de cada lado. El 1 da el tirón sobre la masa. El término siguiente da el tirón sobre el giro.
2. Universal quiere decir I₀ + Ī₀ = S₀ + S̄₀ en todos los estados. Como son campos locales, I = S e Ī = S̄.
3. El coeficiente de S en ese producto es σ/k, con k el nivel de S. Luego **k = σ**, y ninguna otra corriente aparece.
4. Un campo de giro σ pesa al menos σ²/2k = σ/2. Así a ≥ σ/2 y b ≥ σ̄/2. Sumando, a + b ≥ 1. Pero a + b = 1.
5. Luego hay igualdad: **σ = 2a, σ̄ = 2b**, y U es solo una fase, U^± = e^{±iqφ} con q² = 2a.

*core-lightspin llega por otro camino a lo mismo:* el gravitón es una fase pura y la gravedad lee 2a η_izq + 2b η_der (R15020, R15021). Aquí se añade que **el giro propio de todos los estados es ése**, no solo el de los estados sin masa. Es la hipótesis 2, y hace falta en la sección 3.

*Dos consecuencias.*

- **La lectura «giro 1 en cada lado» de 18 + 6 cae ya aquí.** Era la de core-joining y core-loop12. El superviviente real tiene gravitón (3/2, 1/2).
- k_izq − k_der = 2a − 2b = (diferencia de contenidos)/12. Es R14321 exacta, no solo en paridad, *cuando los dos lados cuestan menos de 1 y suman 1*.

Con esto, para cualquier partícula sin masa de giro propio (u, v), el gravitón deja ((1 − x)/x)^{u + v}: justo lo que pide su helicidad. **Las potencias ya no distinguen nada.** La luz con giro (1/2, 1/2) pasa, y también (1, 0).

## 3. El argumento que quita 18 + 6

### 3.1 W existe (R15041)

1. Los bosones tienen S entero. Girar una vuelta es, en ese sector, la identidad.
2. Cerrar la cuerda tras girar un ángulo es seguir el flujo de S. Con una vuelta entera se vuelve al mismo conjunto de estados. El estado más bajo pasa a **W = U⁺ Ū⁻**, de pesos (a, b).
3. Es sin masa, de helicidad 2a − 2b, y su peso de superficie, 1/2, es el del gravitón: el signo lo deja pasar.

*Usa que la teoría es completa a un lazo.* Es la hipótesis L2 de core-loop12, la misma que da costes con diferencia 0 o 1/2.

### 3.2 Gravitón (+2) contra gravitón (−2) (R15042, R15043)

Primer nivel pesado: pesos (7/4, 5/4), helicidad máxima 5/2 + 3/2 = 4. La inicial es 2 − (−2) = 4. *Solo cabe giro 4, y una vez.* La probabilidad de cada helicidad m debe ser C(8, 4 − m) x^{4+m}(1 − x)^{4−m}.

| m | Pide | Da el tirón de la gravedad, costes a, b |
|---:|---:|---|
| 4 | 1 | 1 |
| 3 | 8 | 8(a + b) = 8 |
| 2 | 28 | 64ab: 16 en 12 + 12, **12 en 18 + 6** |

*¿Qué más puede llevar la unión?* Los demás términos llevan carga total 0 bajo lo que no es φ, φ̄, porque los gravitones son neutros ahí.

1. Un término con carga (u, v) y n derivadas ∂X necesita n ≥ |u + v|, de la misma paridad, para no tener giro.
2. Los que no están en (3/4, 5/4) o (7/4, 1/4) producirían estados en m² = ±1/2, donde no hay giro 4. Fuera.
3. Con u + v = 1 y una ∂X⁻ queda **R-pieza:** ∂X_izq⁻ × (peso (3/4, 5/4)), y **L-pieza:** ∂X_der⁻ × (peso (7/4, 1/4)). Si la ∂X va en el otro lado, la helicidad 0 no se apaga cuando x → 1. Fuera.
4. Excitar φ en el lado que no lleva la pieza da |2xp − q − p|². Debe apagarse en x = 1, así que **p = q**: ese lado es exactamente U⁺, o Ū⁺. La R-pieza es U⁺ × R, con R de peso 5/4 y giro −1/2. Añadir ∂φ, o derivar el resto, también falla, contando el término del cambio de coordenadas en la unión.
5. Con u + v = 0 y dos ∂X haría falta p = ±q en los dos lados. Solo pasa si a = b. *Es el compañero escalar de 12 + 12.*
6. Con u + v = 0 y ninguna ∂X solo cambia m = 0.
7. Las dos ∂X en un lado, con pesos s y t para izquierda y derecha: la helicidad 2 pide s = t y la helicidad 0 pide s = −t. **Fuera, mezclas incluidas.** Cierra el hueco de R14942 cuando a + b = 1, sin usar su cuenta, que core-lightspin corrige.

Sean n_R, n_L las normas de las piezas. En 18 + 6:

    m = 2:   n_L + n_R = 28 − 12 = 16
    m = 1:   2 n_L + 6 n_R = 56        ⇒   n_L = 10,  n_R = 6

### 3.3 Gravitón (+2) contra W (−1) (R15044)

W⁻ = U⁻Ū⁺. La diferencia de helicidades es 3, y la máxima alcanzable con estas cargas también es 3. *Solo giro 3, una vez:* 1, 6, 15, 20, 15, 6, 1.

- Extremo de abajo: el tirón de la gravedad da **1 y 6**. No se ajusta nada. *Control interno de la sección 2.*
- Extremo de arriba: solo contribuye la R-pieza. Da n_R y 6 n_R, y se pide 1 y 6: **n_R = 1**.

**6 ≠ 1. Contradicción.** ∎ *(R15045)*

**Control, 12 + 12.** W es un escalar. Su choque pide 1, 4, 6, 4, 1 en un lado, con seis piezas interiores. El choque de gravitones pide también seis por lado, con el compañero escalar incluido. La supercuerda pasa.

### 3.4 Lo que no hace falta

Ni color, ni fuerza débil, ni luz observada, ni «luz y gravitón giran con el mismo campo». El único dato de color entra en 6 + 6.

## 4. Paso 1 por choques, entero (R15046)

1. Energía por trozos: contenido = 24 × coste.
2. Unión en un punto: pesos 6 − 3(a + b). El tirón pide 2 + (a + b) + m, si los dos lados cuestan menos de 1. Luego a + b = 1 − m/4.
3. Un lazo, todo bosón o fermión: a − b = 0 o ±1/2.
4. Si un lado cuesta 1, el otro cuesta 1 o 1/2: **24 + 24, 24 + 12** (R14941).
5. Si los dos cuestan menos de 1, a + b es 1 o 1/2 (R15021):
   - a + b = 1: **12 + 12** o 18 + 6. *La segunda cae por la sección 3.*
   - a + b = 1/2: 6 + 6. *Cae porque nuestro color no cabe:* pide 25/3 (R15007).
6. El quark de giro 1/2, con color y débil, quita 24 + 24 y 12 + 12 (R15008). Queda **24 + 12**. Topes: 26 y 10.

### Lista completa de premisas que sustituiría a la premisa 3

| Premisa | Tipo | ¿Nueva? |
|---|---|---|
| Cerrada, débil, espacio plano, un vacío, normas positivas | IMPUESTO | no |
| Un observador muy rápido corta la cuerda en trozos iguales; la energía se suma | IMPUESTO | de core-observer |
| Unión en un punto, siempre igual, que no sabe las longitudes | IMPUESTO | de core-joining |
| La gravedad es una vibración suya | IMPUESTO | no |
| Hay una partícula sin giro cuyo interior no siente el giro propio | IMPUESTO, técnico | de core-joining |
| Giro propio repartido en corrientes de cada lado | DEDUCIDO con hipótesis (R14521) | no |
| Un lazo consistente y completo; cada operador es bosón o fermión | IMPUESTO | de core-loop12 |
| La pareja del gravitón en la unión es su conjugada, sin más niveles, si a + b = 1 | DEDUCIDO del peso | no |
| Choques de cuatro cuerdas: la primera vibración pesada llena giros completos | OBSERVADO como relatividad; *se extrapola* | **sí** |
| La gravedad tira del giro propio igual en todos los estados | OBSERVADO como relatividad en 4D; *teorema a orden árbol*; se extrapola a cuerdas pesadas | **sí** |
| Choques relativistas y con probabilidades positivas | OBSERVADO en 4D; *se extrapola* a la escala de la cuerda | no |
| La carga de color es una corriente de un lado | IMPUESTO; solo para 6 + 6 | de core-loop12 |
| Hay color, y quarks de giro 1/2 con color y débil | OBSERVADO | no |

**Lo que quita 18 + 6 y no estaba en core-lightspin:** el lazo *completo* y el tirón del giro en cuerdas pesadas. *Si se rechaza una de las dos, 18 + 6 sobrevive.*

**No hacen falta:** la luz, «luz y gravitón llevan el giro en el mismo campo», ni «giro 2 = 1 + 1 y nada más en la unión», la frase que core-lightspin proponía añadir.

**¿Es más débil que la premisa 3?** Más larga, y cada línea habla de un solo observador o de choques. No sé ordenarlas: el lazo «completo» es también una frase sobre la superficie. **D = 8 sigue usando la premisa antigua** (R14782).

## 5. Impuesto, observado, deducido, contraejemplo

- **Impuesto:** la tabla anterior.
- **Observado:** relatividad y gravedad; color y quarks, solo donde se dice.
- **Deducido:** σ = 2a; W; n_R = 6 y 1; no hay 18 + 6.
- **Contraejemplo buscado:** el lazo 18 + 6 con E₇ de core-loop12. Tiene 12 gravitones o más, y aquí se pide uno: no lo contradice ni lo prueba.
- **No sale:** D = 4, 1/6, los primos 2 y 3.

## 6. Fuentes abiertas

| Fuente | Qué uso |
|---|---|
| [arXiv:1406.6987](https://arxiv.org/abs/1406.6987), resumen | a orden árbol, la invariancia de la gravedad fija el tirón blando y sus dos órdenes siguientes |
| [arXiv:1406.6574](https://arxiv.org/abs/1406.6574), resumen | lo mismo por otra vía; en cuatro dimensiones fija el operador entero |
| [arXiv:1404.4091](https://arxiv.org/abs/1404.4091), resumen | el orden siguiente viene del giro total |

*Solo los resúmenes.* Las probabilidades 1, 8, 28… son las funciones de giro habituales; las uso de memoria, y el programa solo comprueba los binomios. No he buscado si 18 + 6 está excluida en la literatura.

## 7. Límites

1. **Lo que hay que atacar:** el paso 2 de la sección 2 (I = S en todos los estados) y la lista 3.2, puntos 2 a 5. El programa comprueba las normas, no que la lista esté completa.
2. W usa un lazo completo. Sin ese lazo, 3.2 solo no contradice nada: 10 y 6 son positivos.
3. Orden más bajo, primer nivel pesado, D = 4.
4. Supone un solo gravitón y una sola pareja en la unión.
5. La sección 1.4 es un recuento de pesos, no una unión construida.
6. a + b = 1/2 depende de R15007 y R15021; no los he revisado. R15021 es heurístico.
7. Ejecutado: `core_onecharge.py` y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

- **R15040** (symbolic, with hypotheses): If both sides cost less than 1 and the costs add to 1, equal pull of gravity on own spin forces each half of the graviton to be a pure phase with spin twice its cost, and own spin level equal to that spin
- **R15041** (symbolic, with hypotheses): Closing the string after one full turn gives a massless companion of the graviton of helicity 2(a_L - a_R): 0 for 12 + 12 and 1 for 18 + 6
- **R15042** (symbolic): Two gravitons of opposite helicity reach the first massive level only with spin 4; the graviton pull alone gives 1, 8 and 64 a_L a_R of the required 1, 8, 28
- **R15043** (symbolic, with hypotheses): In 18 + 6 the remaining pieces of the joining must have norms 10 and 6
- **R15044** (symbolic, with hypotheses): In 18 + 6 the collision of a graviton with its spin 1 companion asks norm 1 for the second piece
- **R15045** (symbolic, with hypotheses): VERDICT: 18 + 6 falls, by R15043 against R15044; no force or light is used, and 12 + 12 passes the same test
- **R15046** (heuristic): Step 1 by collisions, one loop and observed colour leaves 24 + 24, 24 + 12 and 12 + 12, without one surface for all observers; D = 8 still uses the old premise
- **R15047** (symbolic): In 18 + 6 colour fits: massless carriers are colour neutral on the side of 6, and the adjoint fits on the side of 18 from level 2 (own spin 1/2 + 1/2) or 5 (all own spin on the side of 18)
- **R15048** (heuristic): That a charge carried by a current of one side forces its carrier to spin on the other side is not proved; three-string joining and weights allow a half and half carrier and one with charge and spin on the same side, so colour alone leaves 18 + 6 alive
- **R15049** (symbolic, with hypotheses): When the costs add to 1, the first level excludes joinings with both momenta on one side, mixtures included

Dependencias: R15040 de R14521, R14940 y R15020; R15041 de R15000 y R15040; R15043 de R15040 y R15042; R15044 de R15041; R15045 de R15043 y R15044; R15046 de R14941, R15000, R15007, R15021 y R15045. Libres: R15050 a R15059.

**Enmiendas:** R14947, R15008 y R15027, «18 + 6 excluida en R15045, con un lazo completo y tirón igual del giro»; R15009, «su condición sobre el color no hace falta»; R14942, «mezclas cerradas en R15049 si a + b = 1».

## 9. Siguiente paso

Un lector hostil de las secciones 2 y 3.2, a ser posible Astra. Si aguanta, una pregunta: *¿quita el mismo choque de dos gravitones a 6 + 6?* Entonces tampoco haría falta el color.

**Mapa:** ninguna cuerda cambia de estado.
