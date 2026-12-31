- **Eslabón de la ley:** la línea 3a, «solo queda el 4», en su mitad débil: el protón deja 4 o menos. **Decisión en 4D que cambia:** esa mitad deja de ser solo una estimación. Es un teorema *en un modelo* más un recuento de dimensiones para lo que el modelo no lleva.
- **Impuesto:** espacio plano; fuerza débil en la cuerda y que actúa al instante; piezas que se excluyen, si son muchas.
- **Deducido:** por encima de 4, un cuerpo de quarks *pesa lo que pesan sus quarks sueltos*, y si son ligeros no hay cuerpo.
- **Seguir o cerrar:** se cierra. No he encontrado ningún cuerpo que lo rompa. Falta solo que otro modelo repase la prueba de la sección 4.

# core-nobind: ¿puede una fuerza débil hacer un protón en más de 4 dimensiones?

> **Nota del 31 de diciembre de 2026, integración 92.** Registrado como R14920 a R14929. Programa repetido, misma salida. **CORRECCIÓN, por delante de todo el texto ([core-weight](core-weight.md), control de Astra, suyo):** que los quarks se puedan separar por encima de D = 4 está *puesto a mano*, no deducido. «La respuesta: no» y «el color no crece» necesitan «si lejos no aparece otra fuerza». El camino es una **estimación**; no es la frase principal. R14921, R14922, R14924 y R14927 entran con el enunciado corregido. No se cambian R14860 ni R14865 a «teorema».

## Una página para el propietario

**La respuesta: no, en el modelo.** Y la razón cabe en tres pasos.

1. **Una fuerza débil casi no cambia el peso.** Si a todas las distancias es débil, un cuerpo pesa lo que pesan sus piezas sueltas, menos un pellizco. Un átomo es así: el hidrógeno pesa lo que el protón más el electrón, menos una parte en cien millones.
2. **El protón no es así.** Pesa unas *cien veces* más que sus tres quarks. Si se pudieran separar gastando poco, se separarían solos. Aguanta porque separarlos cuesta cada vez más: el color *crece* con la distancia.
3. **Por encima de 4 el color no crece.** En la cuerda es débil, y al alejarse se reparte. Este es su tirón, comparado con el que haría falta para sujetar algo:

| dimensiones | cada vez que me alejo diez veces | a la distancia del protón |
|---:|---|---|
| **4** | **aguanta, y crece un poquito** | **sujeta** |
| 5 | se divide por 10 | 10⁻¹⁸ |
| 6 | se divide por 100 | 10⁻³⁶ |
| 7 | se divide por 1000 | 10⁻⁵⁴ |
| 8 | se divide por 10 000 | 10⁻⁷² |

*Sigue tú:* en 9, se divide por 100 000 y llega a 10⁻⁹⁰.

**¿Y si ajusto la fuerza a mano, justo en el borde de atar?** Se podría esperar un cuerpo flojo y enorme. Astra vio que en 8 no sale. Vale así en general: para dos trozos lentos, la parte del cuerpo que queda a más de diez veces el alcance de la fuerza es, como mucho,

| dimensiones | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|
| parte que queda lejos | sin tope | 1 de 10 | 1 de 100 | 1 de 1000 | 1 de 10 000 |

**La frase.** *Una fuerza que es débil en la cuerda y se gasta al alejarse no puede hacer un protón: un cuerpo así pesaría lo que sus quarks, y el protón pesa cien veces más. Por encima de 4 dimensiones, toda fuerza se gasta. La mano del quark pide 4, 8, 12… Solo queda el 4.*

**¿Ya puede ser la frase principal?** Para contarlo a personas, *sí*. Con esta etiqueta: «demostrado en un modelo sencillo; el resto, argumento físico». No se puede decir «demostrado» a secas: nadie ha demostrado nada así para el color completo.

**Qué intenté para romperla.** Cuerdas que giran, paredes, estrellas, agujeros negros, núcleos muy pesados. Los hay enormes. Pero todos pesan más que la cuerda, o pesan lo que sus piezas, o no son de tres quarks.

**¿Explica el 4?** No. Lo liga a dos hechos medidos: la mano y el peso del protón.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14920 a R14933, solo propuestas. Programa: [core_nobind.py](../scripts/core_nobind.py), unos 25 segundos; salida: [core_nobind.txt](../data/core_nobind.txt). Un autor, sin revisar. Las herramientas son conocidas; no reclamo novedad. Los informes [core-light](core-light.md) y [core-lumps](core-lumps.md) ya tenían el caso eléctrico (R13462, R13480). *Lo nuevo aquí:* el color, el peso, los estados por encima del umbral y el tamaño.

## 1. El modelo

Unidades: longitud de la cuerda = 1. **d = D − 1** es el número de direcciones de espacio.

    H = Σᵢ √(pᵢ² + mᵢ²) + Σ_{i<j} U_ij ,     U_ij ≥ −κ · min(1, 1/r^(D−3))

- **κ** es la mayor atracción de un par. Con color, κ = g² × (número de color) × G_d, con G_d = Γ(d/2 − 1)/(4π^(d/2)).
- Por debajo de la cuerda solo pido que la fuerza no pase de κ. Para excluir también energías altas (T1b), que tampoco cambie más deprisa: r × pendiente ≤ (D − 3)κ.
- «Cuerpo» es un estado que no se deshace: una función de onda que se puede normalizar, con el centro quieto.

**Desigualdades usadas.**

| Nombre | Enunciado | Fuente |
|---|---|---|
| Hardy | p² ≥ (d − 2)²/(4r²) | [Frank, Lieb y Seiringer](https://arxiv.org/abs/math/0610593), ec. 2.1 y 2.2, con s = 1 |
| Kato y Herbst | \|p\| ≥ c_d/r, c_d = 2Γ²((d+1)/4)/Γ²((d−1)/4) | la misma, con s = 1/2 |
| Raíz | si A ≥ B ≥ 0, entonces A/√(A+m²) ≥ B/√(B+m²) | a mano: A/√(A+m²) = (1/π)∫₀^∞ A/(A+m²+λ) dλ/√λ, y cada trozo crece con A |
| Fuerza como suma de bolas | 1/r^(d−2) es suma, con pesos positivos, de «los dos en la misma bola» | [Hainzl y Seiringer](https://arxiv.org/abs/math-ph/0107011), ec. 1 y 2 |
| Exclusión en una bola | con n fermiones y q clases, al menos n − q se mueven | idea de [Lundholm y Solovej](https://arxiv.org/abs/1108.5129) y [Lundholm, Nam y Portmann](https://arxiv.org/abs/1501.04570), lema 11; aquí con prueba propia |

El artículo original de Herbst (1977) *no se dejó abrir*; lo citan las dos fuentes de Frank.

## 2. Teorema 1: pocas piezas (R14920, R14921)

Sean N piezas y κ_N = (N − 1)κ. Para un mesón y para un protón sale lo mismo: κ_N = g² C G_d, con C = 4/3.

**T1a. Sin masa.** Si κ_N ≤ 2c_d, entonces H ≥ 0. *Prueba.* Fija todas las piezas menos una. Kato da |pᵢ| ≥ c_d/|xᵢ − xⱼ| para cada j. Promedia sobre los N − 1 vecinos y suma en i: Σ|pᵢ| ≥ (2c_d/(N − 1)) Σ_{pares} 1/r. Y min(1, 1/r^(D−3)) ≤ 1/r si D ≥ 4. ∎

**T1b. Con masa y a cualquier energía.** En D ≥ 5, si κ_N < 1 no hay *ningún* cuerpo, ni por debajo ni por encima del umbral, salvo que alguna pieza cumpla

    m ≥ ((D − 3)/2) · √(1/κ_N² − 1)      en masas de cuerda.

*Prueba.*

1. En un cuerpo quieto, estirar un poco no cambia la energía a primer orden (teorema del virial; vale porque U y r·U′ son acotados). Así, media de Σ p²/√(p²+m²) = media de Σ r·U′ ≤ (D − 3) κ · Σ min(1, 1/r^(D−3)).
2. Hardy más raíz: p²/√(p²+m²) ≥ h/(r√(h + m²r²)), con h = (D − 3)²/4.
3. El lado izquierdo, comparado con 1/r^(D−3), pierde lo menos posible en r = 1 cuando D ≥ 5: el cociente r^(D−4)/√(h + m²r²) no baja al alejarse.
4. En r = 1, para que haya cuerpo hace falta √(h + m²) ≥ (D − 3)/(2κ_N). Eso es la masa mínima de arriba. ∎

**En D = 4 falla el punto 3**, y debe fallar: el cociente cae como 1/r, así que lejos siempre gana la fuerza. Son los átomos.

| D | c_d | κ que ata dos piezas sin masa (programa) | basta κ_N menor que | masa mínima si κ_N = 1/10 |
|---:|---:|---:|---:|---:|
| 5 | 1,09 | 3,9 | 1 | 10 |
| 6 | 1,57 | 5,6 | 1 | 15 |
| 7 | 2,06 | 7,1 | 1 | 20 |
| 8 | 2,55 | 8,4 | 1 | 25 |
| 10 | 3,53 | 11,0 | 1 | 35 |

*Sigue tú:* la última columna sube 5 por dimensión. En D = 8, sin masa, haría falta g² mayor que 632.

**T1c. Tampoco dura un rato largo.** Para dos piezas sin masa, la misma cuenta da la velocidad: la distancia entre ellas crece al menos como 2t × (1 − κ(D−3)/2c_d)(1 − κ/(D−3)) × (energía media / energía cuadrática media). Un grupo de tamaño R se abre en un tiempo de orden R.

## 3. Teorema 2: el peso (R14922)

Supón que la atracción total cumple −U ≤ ε Σ|pᵢ| con ε < 1. Entonces, para cualquier masa,

    √(1 − ε²) · Σm  ≤  peso del cuerpo más ligero  ≤  Σm .

*Prueba.* Abajo: √(p²+m²) − ε|p| ≥ m√(1 − ε²), término a término. Arriba: las piezas, lejos unas de otras, tienen energía Σm, porque la fuerza se apaga. ∎

- **ε para tres quarks:** ε = κ_N/(2c_d) = (4/3)g²G_d/(2c_d). Con g² = 4π, que ya es fuerte: 0,19 en D = 5 y 0,020 en D = 8. El pellizco es ε²/2: 2 partes en 10 000 en D = 8.
- **El protón:** peso/Σm ≈ 100. Está *por encima* del umbral. En el modelo un cuerpo así puede soltar sus tres quarks. T1b dice además que ni siquiera existe como estado exacto.
- **También vale en D = 4** si la fuerza es débil *a toda distancia*: átomos. El protón escapa porque allí el color no se apaga y «arriba» deja de valer: no hay quarks sueltos.

*Esto cambia el papel de cada palabra.* Lo que hace el trabajo no es «grande»: es **«pesa mucho más que sus quarks»**.

## 4. Teorema 3: cualquier número de quarks (R14923, R14924)

Hace falta para el mar de quarks y antiquarks del protón. Sean fermiones con q clases en total (color, sabor, espín y antiquarks), y δᵢ la distancia de i a su vecino más próximo.

**A. El color no se suma (R14923).** Si la forma de la fuerza es suma de bolas de radio 1/2 o más,

    U ≥ −K Σᵢ max(1, δᵢ)^(−(D−3)) ,     K = g² C G_d w(0)/2 .

*Prueba.* En una bola con n piezas, Σ_{i<j} TᵢTⱼ = ½(C_total − ΣCᵢ) ≥ −½ n C, y vale 0 si n < 2. La pieza i solo cuenta en bolas de radio δᵢ/2 o más. ∎ Aquí trabaja la neutralidad: el gasto es n, no n². *Comprobado con cinco quarks y todos sus estados de color.*

**B. La exclusión paga (R14924).** Σ|pᵢ| ≥ c Σ 1/δᵢ, con c = c(d, q) > 0 para todo N. *Prueba.*

1. *Bolas.* |p| = k ∫dt t^(−d−2) ∫dz (1_B − P_B), con B la bola de centro z y radio t, y P_B el promedio en ella. Es la fórmula exacta de |p| con núcleo A/r^(d+1), agrupada por bolas. *(Constante k comprobada por otra vía.)*
2. *Pauli.* En B, Σᵢ P_B ≤ q. Con n piezas quedan n − q, y n − q ≥ n/2 si n ≥ 2q.
3. Sea Tᵢ la distancia de i a su vecino número 2q. Toda bola que contenga a B(xᵢ, Tᵢ) cuenta, y sumando sale Σ|pᵢ| ≥ a₁ Σ 1/Tᵢ, con a₁ = k·vol/(2(d+1)).
4. *Vecino mucho más próximo que Tᵢ.* Fija las demás. Sea Sⱼ el radio que encierra 2q vecinas de j, sin contar i. Las bolas B(xⱼ, Sⱼ/2) cubren cada punto 2q veces como mucho: la mayor contiene los centros de las otras.
5. En cada bola de radio ρ, Kato con un corte suave: |p|_B ≥ (c_d/2)/r para r < ρ/2, menos e/ρ, con e = 4A·d·vol. Sumando: Σ|pᵢ| ≥ (c_d/4q) Σ_{próximos} 1/δᵢ − 2e Σ 1/Tⱼ.
6. *Los no próximos.* Si δᵢ ≥ Sⱼ/4, entonces Tᵢ ≤ 5δᵢ. Luego Σ1/δᵢ ≤ Σ_{próximos} 1/δᵢ + 5Σ1/Tᵢ.
7. El paso 3 paga los dos restos: c = (c_d/4q)/(1 + (5c_d/4q + 2e)/a₁). ∎

**C. Juntas.** ε = K/c. Si ε < 1, vale el teorema 2 para *todo* N. Además, si ninguna pieza tiene un vecino a menos de R, ε se divide por R^(D−4). *Un cuerpo de tamaño R, con las piezas repartidas, pide g² mayor que una constante × R^(D−4).* Es lo que pedía el encargo.

**Las constantes son malas.** Con 72 clases, κ tiene que ser menor que 3·10⁻⁵ en D = 5 y 4·10⁻⁶ en D = 8. El umbral real estará mucho más arriba. Pero para cuerpos grandes no importa. Con g² = 4π, el teorema ya cubre todo cuerpo cuyos vecinos estén más lejos que esto:

| D | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|
| cuerdas de separación (72 clases) | 15 000 | 120 | 26 | 13 | 8 |

El protón mide 10¹⁸. **Hueco que queda:** muchos quarks *apretados* como la cuerda. Para el caso eléctrico, R13480 y R13540 dan números mejores en D = 5 a 7.

## 5. Atar no es lo mismo que ser grande (complemento de Astra, comprobado; R14925)

Dos trozos lentos, sin giro entre ellos. La fuerza dentro de R es *cualquiera*, fuerte o ajustada. Fuera, 2μV ≥ −a/r².

**Comprobado.** Con f = r^(−p) y p(d − 2 − p) = a, la derivada de r^(d−1) f² (u/f)′ es r^(d−1) f u [2μB + 2μV + a/r² + …] ≥ 0, y se anula lejos. Luego u/f baja y el cuerpo cae al menos tan deprisa como f. Para a = 0, p = d − 2.

**En D cualquiera**, con a = 0 y aunque la energía de atadura sea cero:

    parte exterior más allá de x·R  ≤  1/x^(D−5)
    distancia cuadrática media     ≤  R √((D − 5)/(D − 7))

| D | probabilidad lejos | distancia cuadrática media |
|---:|---|---|
| 4, 5 | sin tope: halos de cualquier tamaño | sin tope |
| 6 | 1/x | sin tope: crece como 1/B^(1/4) al bajar la energía de atadura B |
| 7 | 1/x² | sin tope, pero solo como la raíz de un logaritmo |
| **8** | **1/x³** | **√3 R** |
| 9 | 1/x⁴ | √2 R |
| 10 | 1/x⁵ | √(5/3) R |

- **Dónde falla:** la distancia media, en D = 5, 6 y 7. «Casi todo está cerca» falla solo en D = 5.
- Con cola de color fuera, a = 2μκ/R^(D−5). La distancia media sigue acotada si a < (D + 1)(D − 7)/4: es 9/4 en D = 8, como dijo Astra.
- Pozo cuadrado ajustado a cero: 1,25 R en D = 8 (cota 1,73); en D = 6 crece sin parar.
- **Sirve para** quitar la palabra «débil» del corazón de la fuerza en D = 8. **No sirve para** piezas rápidas, tres trozos sin umbral de dos, ni el radio eléctrico.

## 6. Lo que el modelo no lleva

| Falta | Qué se puede decir | Estado |
|---|---|---|
| Radiación, fuerza no instantánea | [g²] = longitud^(D−4). Cada gluón de onda R entra con g²/R^(D−4). En D = 8 y tamaño protón, 10⁻⁷² | recuento de dimensiones |
| Pares quark y antiquark | el teorema 3 vale para cualquier número: añadir pares no baja la energía del vacío. No lleva el término que los crea | teorema en el modelo + recuento |
| Contactos de cuatro quarks | dimensión 2 − D: más apagados todavía. Los fuertes en la cuerda los quita «débil» | recuento |
| Magnetismo sin espín | Hardy y Kato valen con cualquier campo magnético (desigualdad diamagnética; Frank, Lieb y Seiringer, sección 6) | teorema, pocas piezas |
| Magnetismo del espín | no cubierto. En D = 4 hace falta que la fuerza sea pequeña ([Lieb, Siedentop y Solovej](https://arxiv.org/abs/cond-mat/9709171)) | recuento |
| Peso propio de un quark suelto | la mano impide que un quark ligero gane peso con una fuerza débil. Suelto pesa m(1 + orden κ) | argumento conocido |
| Gluones como piezas | no se excluyen; ver abajo | estimación |

**Piezas que no se excluyen, o que se atraen todas (R14926).** Gluones, escalares, gravedad. Con T1a, atar N piezas a distancia R pide N ≥ 2c_d R^(D−4)/κ. Cada una pesa al menos 1/R. Total:

    peso  ≥  (constante) × R^(D−5)/κ      en masas de cuerda.

En D = 5 nunca baja de 1/κ; en D = 8 y tamaño protón es 10⁵⁴/κ. *Nada así es más ligero que la cuerda.* Es el mismo resultado que R14866 para nudos clásicos, ahora también por recuento de piezas. *El número N es del teorema; el peso es una estimación.*

**La teoría completa.** Alrededor de una fuerza débil, ningún acoplo que toque a un quark crece al alejarse por encima de 4 (R14861). [Hashimoto y otros](https://arxiv.org/abs/hep-ph/0010260) (sección 2) esperan ahí una fase de Coulomb, sin masa ganada. *Es lo que falta demostrar.*

## 7. Ataque

| Cuerpo | ¿Grande? | Palabra que lo quita |
|---|---|---|
| **Átomo de quarks muy pesados, D = 5** | **sí, y de verdad:** con mκ > 1 hay una torre infinita de tamaños en progresión | «casi nada de su peso viene de sus quarks»; m ≥ 1/κ cuerdas |
| Lo mismo en D = 8 | hasta (mκ)^(1/3). Para el tamaño del protón, m ≈ 10⁵⁴ | la misma |
| Cuerda que gira | sí: tamaño ≈ peso | «mucho más ligero que la cuerda» |
| Cuerda con extremos estirada | sí | la misma: su peso crece con el largo |
| Cuerda muy excitada, enredada | sí, como la raíz de su nivel | la misma. Puede llevar número de quarks y espín 1/2; se deshace |
| Pared enrollada o anillo que gira | sí | la misma |
| Pared plana infinita | los quarks viven en ella | «dimensiones» son las de los quarks. No es un cuerpo |
| Estrella | sí | «tres quarks». Además pesa lo que sus piezas. Por encima de D = 5 no es estable (R13485) |
| Agujero negro | sí | «más ligero que la cuerda»: pesa como R^(D−3) |
| Bola de escalares (Q-ball) | sí (R13488) | «hecho de quarks»; y pesa mucho (sección 6) |
| Halo ajustado | D = 5 y 6, sí; D = 8, no | en D = 5 y 6: «pesa más que sus quarks». La mano ya quita 5, 6 y 7 |
| Color en su punto fijo fuerte, D = 8 | quizá | «débil en la cuerda» |
| Espacio curvado (AdS₅) | sí | «plano» |
| Muchas clases de quark | κ permitido baja como 1/q, con q clases | «débil contando las clases». Si no, no sé |

**Ningún contraejemplo real.** «Espín 1/2» no quita ninguno por sí solo: se puede borrar de la lista.

## 8. Enunciado final (R14927)

> **Hipótesis.** (H1) Espacio plano con D ≥ 5 direcciones grandes. (H2) Entre quarks, toda fuerza es débil en la cuerda, contando clases, y hacia fuera cae como 1/r^(D−3). (H3) Fuerza instantánea, sin crear ni destruir piezas. (H4) Tres quarks; o cualquier número, con exclusión y separados como en la tabla de la sección 4.
> **Conclusión.** El estado más ligero pesa entre √(1 − ε²)Σm y Σm. Con tres quarks ligeros no hay ningún cuerpo, a ninguna energía.
> **Fuera del modelo:** radiación, pares y espín magnético están apagados por (1/R)^(D−4). *Recuento, no prueba.*

**Con la mano:** D = 4, 8, 12… y D ≤ 4 dan **D = 4**.

**Veredicto: teorema en el modelo + recuento de dimensiones.** Lo bastante bueno como frase principal *para personas*. No sustituye a la prueba del 8 de core-law: aquella no usa este modelo y da además 26 y 10. *Primer punto débil:* H3. En la teoría completa no hay teorema.

## 9. Corrección del «9 %» (R14928)

core-lightroad y core-lowmass dicen «sus quarks aportan un 9 %». Mal dicho. En [Yang y otros](https://arxiv.org/abs/1808.08677), con escala de 2 GeV:

| Parte | % del peso |
|---|---:|
| términos de masa de los quarks (u, d, s) | 9 ± 2 |
| energía de movimiento de los quarks | 33 ± 6 |
| energía del campo de color | 37 ± 6 |
| anomalía | 23 ± 1 |

(Errores sumados en cuadratura; el total no es 100 justo por ellos.) Los quarks *sí* llevan mucha energía. Decir: **«los términos de masa de los quarks aportan un 9 %»**. Y el teorema usa otro número: la suma de las tres masas, unos 9 MeV de 938, **el 1 %**. Son masas a 2 GeV, no de quarks sueltos, que en D = 4 no existen. *El 9 MeV es de memoria (tablas del PDG); no lo he abierto.*

## 10. Límites

- Un autor, sin revisar. Las pruebas son a mano; el programa comprueba constantes y ejemplos, no las pruebas.
- El color completo por encima de 4 sigue sin teorema.
- T1b excluye estados exactos con el centro quieto; los que tardan en deshacerse, solo T1c y para dos piezas.
- La forma «suma de bolas» de la sección 4 es una elección para r < 1; para r ≥ 1 es exactamente 1/r^(D−3).
- Fuentes leídas solo en las partes citadas. No abiertas: Herbst 1977 y Lieb y Yau 1988.

**Ejecutado:** `core_nobind.py` y `ruff` sobre él. Ni pytest ni Lean.

## 11. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14920 | For N pieces with pair attraction at most kappa min(1, r^(3-D)), H >= 0 without masses if (N-1) kappa <= 2 c_d; three quarks in a singlet give (N-1) kappa = (4/3) g^2 G_d | theorem in the model, by hand; Kato-Herbst from literature |
| R14921 | In D >= 5 with (N-1) kappa < 1 no body exists at any energy unless some piece has m >= ((D-3)/2) sqrt(1/((N-1) kappa)^2 - 1) string masses | theorem in the model, by hand (virial, Hardy); extends R13462 above threshold |
| R14922 | If the attraction is at most eps times the sum of momenta at every distance, the lightest body weighs between sqrt(1 - eps^2) and 1 times its separated pieces | theorem in the model, by hand |
| R14923 | The colour energy of any number of quarks is at least -K sum max(1, delta_i)^(3-D): it grows as N, not N^2 | by hand; five quarks checked by program |
| R14924 | For fermions with q states, sum of momenta >= c(d, q) sum of inverse distances to the nearest neighbour, for every N, with explicit c; hence no body of any number of weakly coloured light quarks | theorem in the model, by hand; constants far from sharp |
| R14925 | Two slow clusters tuned to zero binding by any force of range R: outside probability beyond xR at most x^(5-D), rms at most R sqrt((D-5)/(D-7)); the rms bound fails for D <= 7 and the probability bound for D <= 5 | by hand; Astra's proof for D = 8, checked and extended |
| R14926 | Bodies of pieces without exclusion need N >= 2 c_d R^(D-4)/kappa and weigh at least about R^(D-5)/kappa string masses: never lighter than the string for D >= 5 | number by hand, weight heuristic |
| R14927 | VERDICT: in flat D >= 5 a force weak at the string makes no light body whose weight is not that of its quarks: theorem in a potential model, power counting for radiation, pairs and magnetic spin | theorem in the model + heuristic |
| R14928 | The 9 per cent of the proton is the explicit quark mass terms; quark energy adds 33 per cent; the three light masses add up to about 1 per cent | literature (arXiv:1808.08677); the 1 per cent from memory |
| R14929 | Counterexamples tried: heavy quark towers in D = 5, spinning strings, branes, stars, black holes, Q-balls, halos; each is removed by 'lighter than the string', 'heavier than its quarks' or 'three quarks'; 'spin 1/2' removes none | heuristic, list not exhaustive |

R14930 a R14939 quedan libres.

**Dependencias:** R14921 de R14920. R14924 de R14923. R14927 de R14920 a R14926 y R14861.

**Correcciones a R14860-69.**

- R14860 y R14865: cambiar «the upper half is an estimate» por «the upper half is a theorem in a potential model plus power counting (R14927)». Quitar «spin 1/2» del hecho del protón si aparece.
- R14860: añadir que quien trabaja es «pesa mucho más que sus quarks»; el tamaño solo quita objetos de cuerda.
- R14866: extendido a piezas cuánticas por R14926.
- Texto de core-lightroad y core-lowmass (R13526, R13549): «9 %» según R14928.
- R14861 a R14864 y R14867 a R14869: sin cambio.

**Mapa.** «Mano + protón → 4»: *candidato a frase principal*, pendiente de otro lector. Ninguna cuerda cambia de estado.

## 12. Siguiente paso

Que otro modelo repase la sección 4, B, pasos 3 a 6, y busque un fallo en «el protón está por encima del umbral, luego se abre». No hacen falta más cuentas en D = 8.
