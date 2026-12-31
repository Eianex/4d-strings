**Decisión en 4D que cambia: M1 con el campo 104 deja de ir justa entre el Higgs y el protón. Tiene un hueco de unas siete veces, no de 1,2. Sin el 104, M1 sigue sin caber.**

**Lo primero que falla:** el techo, no el suelo. Supone un ángulo tan β = 1. Con 1,5 el techo cae a 1,5 · 10⁷ GeV, justo donde está el suelo, y el hueco desaparece.

# core-protonmix: ¿cuánto sitio tiene M1 entre el Higgs y el protón?

> **Nota del 31 de diciembre de 2026, integración 96.** **El top falla en esos puntos:** 25 GeV en P1 y 124 (de 78 a 168) en P2, contra 172,6 ([core-topmass](core-topmass.md), R15563, R15564). La cuerda no queda decidida. La ventana de masas no cambia.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13880 a R13889, solo propuestas. Un autor, sin revisar; un lazo. M1 = 551D40AD725A.
Programa: [core_protonmix.py](../scripts/core_protonmix.py). Datos: [core_protonmix.json](../data/core_protonmix.json), [core_protonmix.txt](../data/core_protonmix.txt).

## 1. Una página para el propietario

**La pregunta.** Cada partícula tendría una compañera pesada, de masa m_S. *Si m_S es baja, el protón se rompe demasiado pronto: suelo. Si es alta, el Higgs sale demasiado pesado: techo.* ¿Queda hueco?

**Paso 1. Romper el protón pide dos quarks up distintos.** Es una regla del color. En M1 uno de los dos es casi siempre el top, y el top pesa más que el protón: no puede entrar en él.

**Paso 2. La compañera del top puede volverse compañera del up.** A esa facilidad la llamo d: 1 es «se mezclan del todo», 0 es «nunca». Hasta ahora poníamos 1, lo peor posible.

**Paso 3. El suelo baja con la raíz de d.** Cien veces menos mezcla, diez veces menos suelo.

| Suelo de m_S, en GeV | d = 1 | d = 0,1 | d = 0,01 | d = 0 | Con la mezcla que sale en M1 |
|---|---|---|---|---|---|
| P1 | 8 · 10⁹ | 3 · 10⁹ | 9 · 10⁸ | 3 · 10⁷ | **1,0 · 10⁹** ✗ |
| P2 | 1,5 · 10¹⁰ | 5 · 10⁹ | 1,6 · 10⁹ | 1,6 · 10⁸ | **2,5 · 10⁹** ✗ |
| P1 con 104 = 0,05 | 1,6 · 10⁸ | 4,5 · 10⁷ | 1,5 · 10⁷ | 3 · 10⁶ | **1,5 · 10⁷** ✓ |
| P2 con 104 = 0,2 y 56 = 0,01 | 1,2 · 10⁸ | 1,7 · 10⁷ | 1,2 · 10⁷ | 1,2 · 10⁷ | **1,4 · 10⁷** ✓ |

**Paso 4. ¿Qué mezcla sale en M1?** Ni 1 ni 0: *unas centésimas* entre top y up. Aunque todas las compañeras nacieran con la misma masa, bajar desde la escala de la cuerda ya deja d ≈ 0,02. Las cargas de M1 no lo prohíben, pero cobran tres o más campos por cada cambio de familia.

**Paso 5. El techo.** 1,0 · 10⁸ GeV, entre 0,5 y 2 · 10⁸ por errores. Solo con tan β = 1 y gauginos de 3000 GeV:

| tan β | 1 | 1,5 | 2 | 3 |
|---|---|---|---|---|
| Techo, GeV | 1,0 · 10⁸ | 1,5 · 10⁷ | 1,5 · 10⁶ | 1,3 · 10⁵ |

**La ventana de M1 con el 104: de 1,5 · 10⁷ a 1,0 · 10⁸ GeV.** Lo malo de ambos lados a la vez: de 2,6 a 5 · 10⁷, aún abierta. Con mezcla total, d = 1: cerrada por poco.

**Elegido contra reproducido.** Elegido: el punto, m_S, los gauginos, tan β = 1. Medidas reproducidas: *ninguna*. El punto con 104 está en equilibrio solo hasta ocho campos (`core-review104`). **Qué añade a 26 → 10 → 4:** nada; el 4 se pone a mano.

**Veredicto:** *abierta con el 104, si tan β está cerca de 1; cerrada sin el 104.*

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, D = 4, los cuatro puntos y sus valores | **IMPUESTO** | elegidos |
| Gauginos y higgsinos a 3 TeV; una sola m_S para las demás | **IMPUESTO** | elegido |
| tan β = 1, sin mezcla de stops | **IMPUESTO** | lo más favorable para el techo |
| Compañeras con masas iguales en la cuerda, o una por clase | **IMPUESTO** | hipótesis de trabajo |
| Masas de quarks y leptones, su mezcla, Higgs, límites del protón | **OBSERVADO** | – |
| Elementos de matriz del protón | **OBSERVADO** (retículo) | *2111.01608* |
| Suelo contra d | **DEDUCIDO** | *numérico*, ocho sorteos de acoplos, seis de fases |
| d entre top y up ≈ 0,02 por la bajada | **DEDUCIDO** | *numérico; logaritmo principal* |

## 3. El proceso, paso a paso (R13880)

**Paso 1.** Una pareja pesada de quarks d se intercambia y deja un contacto de cuatro: dos son materia y dos son compañeras. Hay dos tipos: Q Q Q L (izquierdas) y u u d e (derechas).
**Paso 2.** Un lazo cambia las dos compañeras por materia. Lo hace un gluino, un wino, un bino o un higgsino.
**Paso 3.** Quedan tres quarks y un leptón. El protón se rompe.

Precio de cada lazo, sin el factor común M/m_S² (M es la masa del gaugino, m_S la de las compañeras):

| Lazo | Precio | Sobre quién actúa | ¿Necesita que las compañeras cambien de familia? |
|---|---|---|---|
| gluino, (4/3) α₃/4π | 4 · 10⁻³ | los dos tipos | **sí** |
| wino, α₂/4π | 2 · 10⁻³ | solo Q Q Q L | no: basta la mezcla medida de quarks |
| higgsino, y_top y_tau/16π² | 10⁻⁴, por 0,04 de mezcla de quarks | sobre todo u u d e | no |

- **Fórmula del suelo.** Amplitud = (contacto de la cuerda) × (lazo) × (matriz del protón) × M/m_S². Por eso el suelo va con la raíz de todo lo demás, también con la de d.
- **Literatura abierta.** Lazos, operadores y bajada: Nagata y Shirai, arXiv:1312.7854, apéndices. Dicen lo mismo del gluino: sin mezcla y con masas iguales no cuenta. Masas medidas a m_Z: 0712.1419.
- **Matriz del protón.** arXiv:2111.01608, límite continuo. Error del 20 % en p → e⁺π⁰ y del 11 al 17 % en p → ν K⁺: *un 10 % en el suelo*. No es lo que manda.
- **Límites usados.** e⁺π⁰ 2,4 · 10³⁴ años y μ⁺π⁰ 1,6 · 10³⁴ (2010.16098); ν K⁺ 5,9 · 10³³ (1408.1195); μ⁺K⁰ 3,6 · 10³³ (resumen de 2208.13188); ν π⁺ 3,9 · 10³² (resumen de 1305.4391).

**Definición de d.** La compañera de la familia i da materia de la familia j ≠ i con amplitud d y fase sorteada; con i = j, amplitud 1. La misma d para Q, u, d, L, e. Si la mezcla es pequeña, d es la mitad del cociente δm²/m_S², con δm² la parte de masa al cuadrado que une dos familias.

## 4. Suelo contra d (R13881, R13882)

Mediana en GeV; entre paréntesis, del 5 al 95 % de los sorteos.

| d | P1 | P2 | P1 + 104 | P2 + 104, 56 |
|---|---|---|---|---|
| 1 | 8,4 · 10⁹ (7,9–10) | 1,5 · 10¹⁰ (1,3–1,8) | 1,6 · 10⁸ (1,1–1,9) | 1,2 · 10⁸ (0,8–1,5) |
| 0,1 | 2,7 · 10⁹ | 4,9 · 10⁹ | 4,5 · 10⁷ (2,7–4,9) | 1,7 · 10⁷ (1,1–2,6) |
| 0,03 | 1,5 · 10⁹ | 2,7 · 10⁹ | 2,5 · 10⁷ (1,4–2,8) | 1,4 · 10⁷ (0,9–2,1) |
| 0,01 | 9,1 · 10⁸ | 1,6 · 10⁹ | 1,5 · 10⁷ (0,8–1,6) | 1,2 · 10⁷ (0,8–2,1) |
| 0,001 | 3,0 · 10⁸ | 5,3 · 10⁸ | 4,9 · 10⁶ | 1,2 · 10⁷ |
| 0 | 2,8 · 10⁷ (2,4–3,7) | 1,6 · 10⁸ (0,9–2,1) | 2,6 · 10⁶ (2,2–3,4) | 1,2 · 10⁷ (0,7–1,9) |
| **deja de bajar en d ≈** | **10⁻⁵** | **10⁻⁴** | **3 · 10⁻⁴** | **0,05** |
| manda antes | u u d e, gluino, e⁺π⁰ | igual | igual | u u d e; Q Q Q L cerca |
| manda después | Q Q Q L y u u d e, ν K⁺ | u u d e con higgsino, ν K⁺ | Q Q Q L con wino, ν K⁺ | Q Q Q L con wino, ν K⁺ |

- **Regla para la cabeza.** Donde manda el gluino, suelo ≈ A √d, con A = 9 · 10⁹ (P1), 1,6 · 10¹⁰ (P2) y 1,5 · 10⁸ GeV (P1 con 104).
- **Cuándo cabría P1 sin el 104.** Con d < 1 a 3 · 10⁻⁴. P2, ni con d = 0: se roza.
- **El producto que manda en u u d e** es el de siempre: (42.0 · 127.0 · 22.0) con (36.0 · 99.0 · 50.0). 42.0 es casi todo el top; 99.0, el positrón.
- **Control 1.** El mismo programa repite los suelos publicados de P1 y P2 (8,3–8,7 · 10⁹ y 1,4–1,6 · 10¹⁰) y casi los de P1 con 104 (1,1–1,3 · 10⁸). En P2 con 104 da 7–10 · 10⁷ contra 9,7–9,9: cuento en estados de masa y ellos en campos.
- **Control 2.** Con compañeras de masa distinta y el lazo exacto, δm²/m_S² = 0,1 da el suelo de la tabla en d = 0,05.

## 5. Qué dice la cuerda sobre d (R13883, R13884)

**Por cargas.** Dos familias se mezclan si un producto de campos encendidos y conjugados compensa su diferencia de cargas. Ninguna pareja principal está prohibida. Menor número de campos, y tamaño del producto mayor que encuentro (unidades de la cuerda, 2,5 por campo, coeficiente desconocido), en P1 con 104:

| Tipo | Parejas de familias (campo, clase) | Campos | Tamaño |
|---|---|---|---|
| Q | 34 (AB) – 41 (AB) | 3 | 0,03 |
| | 41 (AB) – 126 (A) | 3 | 0,01 |
| | 34 (AB) – 126 (A) | 6 | 0,001 |
| u | 36 (AB) – 42 (AB) | 3 | 0,05 |
| | 36, 42 (AB) – 98 (A²) | 4 | 0,005 |
| d | 21 (B) – 127 (A) | 3 | 0,001 |
| | 30 (AB) – 127 (A) | 5 | 0,002 |
| | 21 (B) – 30 (AB) | 6 | 0,0002 |
| L | 39 (AB) – 43 (AB) | 3 | 0,02 |
| | 15 (B) – 43 (AB) | 4 | 0,0003 |
| | 15 (B) – 39 (AB) | 6 | 0,00006 |
| e | 38 (AB) – 45 (AB) | 3 | 0,05 |
| | 38, 45 (AB) – 99 (A²) | 4 | 0,005 |

En P2 con 104 algunos campos valen mucho y salen tamaños de 0,1 a 0,8 con doce o más factores: *ahí esta cuenta no converge y no la uso*.

**Por clase.** Las familias ligeras son mezclas de campos. Si cada clase tiene su propia masa de compañera, girar a los estados ligeros crea d. El giro es grande en Q (34 con 126: 0,75 y 0,24) y en d y L, y pequeño en u: 36 y 42 son de la misma clase y 98 casi no se mezcla. P1 sin 104 se parece. En P2 sin 104 el 98 sí se mezcla con 36 y 42, y d entre los dos up ligeros llega a 0,2.

**Por la bajada.** De la cuerda (5,5 · 10¹⁷) a la pareja (1,2 · 10¹⁶ GeV), los acoplos con quarks pesados cambian la masa de unas familias más que la de otras. Con masas iguales al nacer:

| d, mediana (máximo) | Q 1–2 | u 1–3 | d 1–2 | L 1–2 | e 2–3 |
|---|---|---|---|---|---|
| P1 + 104, masas iguales | 0,07 (0,08) | **0,02 (0,03)** | 0,06 (0,09) | 0,1 (0,1) | 0,09 (0,1) |
| P1 + 104, clases separadas hasta un 50 % | 0,2 (0,4) | **0,02 (0,03)** | 0,09 (0,4) | 0,1 (0,4) | 0,09 (0,1) |
| P2 + 104, masas iguales | 0,001 | **0,02 (0,04)** | 0,002 (0,05) | 0,07 (0,1) | 0,1 (0,2) |

*La casilla que manda, u 1–3, no depende de cuánto se separen las clases.* Suelo que resulta, con clases separadas hasta un 50 % (los otros casos cambian menos del 20 % la mediana):

| | P1 | P2 | P1 + 104 | P2 + 104, 56 |
|---|---|---|---|---|
| Suelo, GeV | 1,0 (0,5–1,4) · 10⁹ | 2,4 (1,5–3,3) · 10⁹ | 1,5 (0,8–2,1) · 10⁷ | 1,4 (0,8–2,6) · 10⁷ |

**Respuesta:** ni orden uno ni cero. *Centésimas entre top y up; hasta cuatro décimas en otros tipos, que pesan poco.* Condición: que la masa de las compañeras nazca cerca de la escala de la cuerda. Si naciera por debajo de 10¹⁶ GeV, la bajada no la mezclaría y d podría ser mucho menor.

## 6. Otros límites y el techo (R13885, R13886)

**Cambios de sabor.** Con gluino de 10 TeV y δ = 0,3, los kaones neutros llegan a compañeras de unos 10⁶ GeV (1308.3653). El efecto cae con m_S²: a 10⁸ GeV queda en *una diezmilésima del límite*, y a 1,5 · 10⁷, en menos de una centésima. No ponen límite a d.

**El techo**, con la cuenta de `core-m1scale` y un cambio cada vez:

| Cambio | Gauginos 3 TeV | Todas a m_S |
|---|---|---|
| central, tan β = 1 | 1,0 · 10⁸ | 9 · 10¹⁰ |
| top ± 0,27 GeV | 0,8 a 1,3 · 10⁸ | 0,35 a 2,7 · 10¹¹ |
| α₃ ± 0,0009 | 0,75 a 1,4 · 10⁸ | 0,3 a 3,5 · 10¹¹ |
| teoría del Higgs ± 1 GeV | 0,5 a 2,0 · 10⁸ | 0,14 a 9,5 · 10¹¹ |
| mezcla de stops 1; máxima | 7 · 10⁷; 2,6 · 10⁷ | 4 · 10¹⁰; 7 · 10⁹ |
| tan β = 1,5; 2; 3 | 1,5 · 10⁷; 1,5 · 10⁶; 1,3 · 10⁵ | 1,1 · 10⁹; 1,9 · 10⁷; 4,6 · 10⁵ |

**¿10⁸ o 10¹⁰?** *10⁸ con gauginos ligeros. De 10¹⁰ a 10¹² solo si los gauginos pesan como lo demás.* En ese caso el suelo de P1 con 104 sube a 2 · 10¹⁰ con d = 0,01 y a 1,7 · 10¹¹ con d = 0,1: el hueco casi se cierra, y las fuerzas fallaban en el punto de M1 donde se miró (R13287).

## 7. La ventana, con cada hipótesis (R13887)

| Punto | Suelo | Techo | Hueco |
|---|---|---|---|
| P1 | 1,0 · 10⁹ (0,5–1,4) | 1,0 · 10⁸ (0,5–2) | **cerrado**, faltan unas 10 veces |
| P2 | 2,5 · 10⁹ (1,4–3,3) | igual | **cerrado**, faltan unas 25 |
| P1 + 104 = 0,05 | 1,5 · 10⁷ (0,8–2,1) | igual | **abierto**, unas 7 veces |
| P2 + 104 = 0,2, 56 = 0,01 | 1,4 · 10⁷ (0,8–2,6) | igual | **abierto**, unas 7 veces |

Qué movería el suelo de los dos abiertos:

- **Mezcla total, d = 1:** 1,6 y 1,2 · 10⁸. Se cierra en el valor central.
- **Las masas y la mezcla de quarks del propio punto**, en vez de las medidas: P2 con 104 sube a 2–7 · 10⁷; P1 con 104 no cambia con d = 0,1. *El punto no da los quarks medidos, así que esto es un aviso, no un error de la cuenta.*
- **Higgsino a m_S y gauginos a 3 TeV:** con d = 0,01, 3,3 (0,9–7,7) · 10⁷ y 2,1 (1,0–4,3) · 10⁷. El techo de ese caso no está calculado. Sin el 104 empeora mucho: más de 10¹⁰.
- **Gauginos y higgsinos a 10⁵ o 10⁶ GeV**, P1 con 104 y d = 0,01: suelo 0,8 y 2,4 · 10⁸, techo 3 y 7 · 10⁸. El hueco baja a unas 3 veces.
- **tan β = 1,5:** suelo y techo coinciden. *Es la hipótesis que decide.*

**Un contraejemplo que lo tumbaría:** una d entre top y up de 0,5, o tan β por encima de 1,5.

**Qué se vería.** La vida del protón va con m_S⁴. Con m_S = 10⁸ GeV y P1 con 104 sale unas 2000 veces por encima del límite de hoy.

## 8. Correcciones a trabajo anterior (R13888)

- **R13667** (conjetura a mano): sin mezcla, 1,9 · 10⁸ (P1) y 3,5 · 10⁸ (P2). Calculado, 2,4–3,7 · 10⁷ y 0,9–2,1 · 10⁸ GeV. Suponía que el contacto con el top lleva un tau; en P1 lleva sobre todo el positrón, y su acoplo es minúsculo. En P2 lleva los tres leptones y la rebaja es menor. La suposición de fondo, d = 0, tampoco vale: la bajada da 0,02.
- **R13665, R13666 y R13764:** los números siguen, pero son el caso d = 1. Con la mezcla de M1, divídanse por entre seis y nueve. La conclusión de R13665 (P1 y P2 no caben) aguanta.
- **El factor 0,04** de `core-proton` y `core-m1scale`: era un argumento físico. En M1 y para el canal que manda, sale 0,02 en amplitud. *En M56, M61 y M62 no lo he calculado.*
- **«Margen de 1,2 a 1,5»** de `core-dpair`: era entre suelo con d = 1 y techo con un error a favor.

## 9. Calculado, sorteado, supuesto

- **Calculado:** los lazos, la bajada hasta 2 GeV, los acoplos de tres campos (0,89 y 0,77, exactos), la mezcla mínima por cargas, el techo.
- **Sorteado:** los acoplos largos (ocho sorteos), las fases de d (seis), las masas por clase (seis).
- **Supuesto:** compañeras cerca de una sola masa; que esa masa nace en la cuerda; ninguna relación entre fases; una d común en la tabla del apartado 4.

**Límites.**

1. Un lazo, y logaritmo principal en la bajada que crea d. El coeficiente de 0,02 puede moverse un factor 2: un 40 % en el suelo. Corto la bajada en 1,2 · 10¹⁶ GeV para todas las parejas; sin el 104 la más ligera seguiría hasta unos 10¹² y mezclaría algo más, en contra de P1 y P2.
2. La bajada del contacto de cinco dimensiones usa solo fuerzas; no lleva el acoplo del top.
3. La mezcla por cargas da permisos y tamaños, no coeficientes. La de u 36–42 podría sumar otro 0,02 o 0,03: el suelo de P1 con 104 subiría a unos 2,5 · 10⁷.
4. No he calculado ninguna masa de compañera de M1: ni m_S ni los gauginos ni tan β.
5. Los puntos con 104 están en equilibrio hasta ocho campos; quedan empujones de diez, once y doce (R13842, R13848).

## 10. Comprobaciones hechas

- `ruff check` del programa: pasa.
- Control de los lazos sin datos de cuerda: dos up iguales no dan u u d e con gauginos (0 exacto); un Q Q Q L simétrico da 0; una inserción pequeña da −δ/2. Límite de la función de lazo con masas iguales: 1/2.
- *Un fallo propio, corregido:* esa función daba cero con todas las masas iguales. Afectaba solo a las variantes «higgsino a m_S» y «todas a m_S», que se rehicieron.
- Suelos publicados, repetidos (apartado 4). Techos centrales de `core-m1scale`, repetidos.
- Sin pytest ni Lean. Sin segundo programa.

## 11. Propuestas de registro (R13880 a R13889)

| ID | Title | Status |
|---|---|---|
| R13880 | In M1 a u u d e contact breaks the proton through gauginos only if superpartners mix families; the up quark pair always holds a heavy one, mostly the top | numerical, loops of 1312.7854 |
| R13881 | Proton floor of M1 against one common mixing d, gauginos and higgsinos at 3 TeV: 8.4e9 to 2.8e7 GeV at P1 and 1.5e10 to 1.6e8 at P2 for d from 1 to 0, as the square root of d down to 1e-5 and 1e-4 | numerical, eight draws, one loop |
| R13882 | The same with 104.0 on: 1.6e8 to 2.6e6 GeV at P1 with 104.0 = 0.05, flat below d = 3e-4, and 1.2e8 to 1.2e7 at P2 with 104.0 = 0.2 and 56.0 = 0.01, flat below 0.05, where Q Q Q L with a wino rules | numerical, eight draws, one loop |
| R13883 | No pair of the main fields of the light families of M1 is kept from mixing by charges; the cheapest mixing takes three fields in every kind, and 36.0 with 42.0 costs about 0.05 | integer program; sizes heuristic |
| R13884 | Equal superpartner masses at the string scale already give d of about 0.02 between the top and the up partners at 1.2e16 GeV, and one mass per class does not change it | numerical, leading logarithm |
| R13885 | Kaon mixing puts no limit on d at 1e8 GeV: the effect is about 1e-4 of the bound | scaling from 1308.3653 |
| R13886 | The Higgs ceiling with gauginos at 3 TeV is 1.0e8 GeV, 0.5e8 to 2e8 with errors, at tan beta 1 without stop mixing; 1.5e7 at tan beta 1.5 and 1.5e6 at 2; 9e10 only with gauginos at m_S | numerical, equations of core-m1scale |
| R13887 | Window of m_S for M1 with 104.0 on: about 1.5e7 to 1.0e8 GeV at both points if tan beta is near 1; none at P1 and P2 without it | VERDICT, provisional |
| R13888 | Without mixing the floors of P1 and P2 are 2.4e7 to 3.7e7 and 0.9e8 to 2.1e8 GeV (corrects the estimate by hand of R13667), at P1 because the contact with the top carries mostly the positron | numerical |
| R13889 | With gauginos and higgsinos from 1e5 to 1e6 GeV the window of P1 with 104.0 = 0.05 and d = 0.01 shrinks to a factor of about 3 | numerical |

R13890 a R13899 quedan libres.

## 12. Siguiente paso

**tan β en M1.** Es lo que decide ahora: con 1,5 no hay ventana. La pregunta concreta: en la matriz de los Higgs de M1, ¿hay una regla que trate igual a los dos que quedan ligeros, o tan β = 1 es otro número elegido? `core-onehiggs` ya mira esa matriz.

**Mapa.** M1: *con el 104 encendido, sitio de 1,5 · 10⁷ a 1,0 · 10⁸ GeV entre protón y Higgs si tan β ≈ 1; sin el 104, no cabe.*

— opus-5.5-high (Opus 5.6)
