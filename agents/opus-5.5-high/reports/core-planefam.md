# core-planefam: ¿son las tres familias los tres planos internos?

> **Nota del 31 de diciembre de 2026, integración 90.** Con una familia por clase, la ronda y los signos forman un grupo de 12; dividir también por la ronda quita las tres familias (R14484, R14486). El corte de SU(5) de 0911.4905 trata igual los tres planos (R14493).

> **Nota del 30 de diciembre de 2026, integración 89.** Registrado como R14400 a R14409. Programa repetido, misma salida.

- **Eslabón de la ley:** qué camino toma el tercer paso, un tercio de vuelta o dos medias vueltas. **Decisión en 4D que cambia:** ninguna frase nueva entra en la ley; los dos caminos siguen abiertos.
- **Impuesto:** dos medias vueltas, y que todas las clases den familias (o que nada distinga los planos), y que el número sea el menor.
- **Deducido:** con eso, una familia por plano y tres en total. Sin eso, también sale 2 + 1 + 0.
- **Seguir o cerrar:** **se cierra** como selector. En los dos caminos «tres» es *el menor número que no es cero* con una frase puesta a mano. Ninguno lo obliga.

## Para el propietario

**La idea.** En el camino de las medias vueltas hay tres clases de cuerda girada. Cada una gira dos planos y deja quieto el tercero. Si cada clase diera una familia, el 3 de las familias sería el 3 de los planos: (10 − 4) ÷ 2 = 3.

**Cuánto da cada clase, por pasos.**

1. Cada clase empieza con 16 familias.
2. Cada operación nueva quita la mitad: 16, 8, 4, 2, 1.
3. Dentro de lo que queda, unas pueden ser familias y otras sus espejos. La resta da siempre 0, 1, 2, 4, 8 o 16.
4. Sumo las tres clases. Sin espejos, solo hay **dos** maneras de hacer tres: **1 + 1 + 1** y **2 + 1 + 0**.

**¿Qué fija «una por plano»?** Una frase más, a elegir:

- *Todas las clases dan familias.* El mínimo es entonces 1 + 1 + 1 = 3. También caben 4, 5, 6…
- *Nada distingue los tres planos al principio.* Entonces las familias van de tres en tres: 3, 6, 12… El menor es 3.

Ninguna de las dos está observada. **Y hay una cuerda publicada con 2 + 1 + 0**, con nuestras tres familias. En una clase conocida de cuerdas, de cada 100 con tres familias solo 11 tienen una por plano.

**¿Vale la cuenta en otras dimensiones?** No como fórmula. Una clase gira una *pareja* de planos. Con 1, 2, 3 y 4 planos hay 0, 1, 3 y 6 parejas. Solo con tres planos hay tantas parejas como planos.

**Las masas.** Hay un Higgs por plano. Si el ligero es el de un plano, una familia pesa mucho y dos nada: *(1, 0, 0), como se ve a grandes rasgos*. Si el Higgs reparte por igual entre los planos, las tres pesan lo mismo, y eso no se ve. La igualdad que daría el 3 tiene que romperla el Higgs.

**Los dos caminos, lado a lado.**

| Lo que se ve | Dos medias vueltas | Un tercio |
|---|---|---|
| Cuatro dimensiones | 8 − 6 + 2 | 8 − 6 + 2 |
| Tres familias | el menor, si nada distingue los planos | el menor, si la red es E6 |
| Una familia muy pesada | permitido a la primera | en E6 no a la primera: salen dos iguales |
| Mezclas entre familias | piden valores encendidos en dos clases | piden romper la igualdad de las copias |
| 1/6, 1/72, 1/144 | no aparecen | 1/72 y 1/144 sí; el 1/6 que paga la energía pide además un 2 |

El primo 3 del propietario sería aquí *el número de planos*, no el orden de un giro. Un empate, con ventaja pequeña de las medias vueltas en la familia pesada.

| **Impuesto** | **Observado** | **Deducido** | **Contraejemplo** |
|---|---|---|---|
| dos medias vueltas; planos iguales o todas las clases con familias; el menor | tres familias, una muy pesada, mezclas | tres clases; 0 o potencia de 2 por clase | 2 + 1 + 0 publicado |

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. Un autor, sin revisar, nivel árbol, con supersimetría en el espacio. Programa: [core_planefam.py](../scripts/core_planefam.py), 36 segundos; salida: [core_planefam.txt](../data/core_planefam.txt). Sin pretensión de novedad.

## 1. Lo que ya estaba

1. **core-halves (R12180 a R12191):** dos caminos de 10 a 4. La clase sin girar no da mano neta. La mano de cada clase la pone la otra media vuelta. «Una familia por plano» quedó como imagen bonita, puesta a mano (R12184).
2. **R12308 y R12309:** copias derechas (2, 2, 2), (1, 2, 1) o (1, 1, 1). Con (2, 2, 2) todo número neto es par y tres es imposible.
3. **core-second2:** nada observado pide el segundo 2 del camino del tercio.
4. **core-copies3 (R13780 a R13790):** en el camino del tercio, familias de tres en tres si solo gira el tercio *y* la red derecha es E6.
5. **core-e6asks (R13820, R13822):** nada observado elige E6; sin ella hay cuerdas de una familia.
6. **core-clocks (R14142) y core-fourhours:** los 768 estados con mano de la cuerda NAHE llevan un reloj de cuatro; 48 familias de 16.
7. **core-equal3, sección 7 (`f1030d20`):** en el camino del tercio, «familias = planos» no es una predicción.
8. **R14041:** la suma con D/2 + 1 fuerzas equilibra el color en D = 4. No dice nada del número de familias.
9. **R12186:** un Higgs de un plano da (m, 0, 0); uno de clase girada, (m, m′, 0).
10. **R8553:** tres familias con dos medias vueltas existen y están publicadas.

**Literatura, abierta en el texto:**

- [hep-th/0403272](https://arxiv.org/abs/hep-th/0403272): el número de generaciones se *asocia* a las tres clases. Se parte de 48; una operación quita la mitad y tres más quitan cada una otra mitad: queda una por clase. Con desplazamientos simétricos solos no hay tres.
- [hep-th/9708112](https://arxiv.org/abs/hep-th/9708112): en los modelos parecidos al estándar cada generación sale de una clase. **También dice** que una clase puede dar más de una y las otras ninguna. El conjunto NAHE no cambia al permutar las tres clases, y las operaciones que se añaden *suelen romper* esa igualdad.
- [hep-th/0606144](https://arxiv.org/abs/hep-th/0606144): estadística de esta clase; lo más frecuente es cero.
- [0911.4905](https://arxiv.org/abs/0911.4905): cuerda con el modelo estándar mínimo; **dos familias en una clase, una en otra, ninguna en la tercera**.
- [hep-ph/9506388](https://arxiv.org/abs/hep-ph/9506388): solo los quarks de carga 2/3 tienen masa a primer orden; el autor da 192 a 200 GeV para el top. *Es una afirmación suya, no nuestra. Depende de los valores encendidos y de la materia intermedia.*

## 2. La cuenta, clase a clase

### 2.1 Cada clase da 0 o una potencia de 2 (R14400)

*Hipótesis:* a los 16 estados de una clase los distinguen cuatro etiquetas de sí o no. Cada operación añadida solo mira un signo. La mano también es un signo, como mucho cuadrático en las etiquetas.

1. Cada condición es una ecuación entre etiquetas. Lo que sobrevive es 0, 1, 2, 4, 8 o 16.
2. El número neto es la suma de signos sobre lo que sobrevive. Una suma así, con signo cuadrático, es 0 o ± una potencia de 2.

*El paso 2 es un hecho conocido (sumas de Gauss sobre el cuerpo de dos elementos). Comprobado aquí entero: 2048 signos sobre 307 subespacios.*

**Límite importante.** Una operación con *cuartos* de vuelta sobre esas etiquetas se sale de la hipótesis. Cuatro etiquetas de valor ±1/2 con suma cero dan 6 estados, no una potencia de 2. Los modelos de tipo estándar usan un cuarto (el vector γ). No he comprobado la regla en ellos.

### 2.2 Maneras de hacer tres (R14401)

| Condición | Maneras |
|---|---|
| ninguna | 1+1+1, 2+1+0, 2+2−1, 4−1+0, 4+1−2, 8−1−4 |
| ninguna clase con espejos netos | **1+1+1, 2+1+0** |
| todas las clases con familias | **1+1+1**, y es el menor total posible |

Tres es impar. Luego alguna clase tiene que dar exactamente 1 o −1: hay que llegar hasta el final de los cortes, con una sola copia.

### 2.3 Contraste con la clase publicada (R14402)

He rehecho la cuenta de hep-th/0606144, con sus ecuaciones (2.4) y (3.1) a (3.6). 200 000 elecciones de signos al azar, semilla fija. *Numérico. Es un control de la regla, no una búsqueda.*

| Familias netas, en valor absoluto | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 8 |
|---|---|---|---|---|---|---|---|---|
| Por ciento | 26,7 | 28,5 | 22,5 | **12,0** | 6,6 | 2,2 | 1,2 | 0,2 |

- Coincide con su figura 1 leída a ojo: 0,26 en cero, 0,146 en ±1 y 0,06 en ±3. *Ese 0,06 dos veces es 12 %, no el «alrededor de 15 %» de su texto y su resumen.*
- Faltan 7, 9, 11, 13, 14 y 15, como dicen ellos. La regla de 2.1 los permitiría: las tres clases no son independientes.
- Ellos quitan los modelos con SO(10) ampliada; yo no.

**¿Cómo se hace el tres?**

| 2 + 1 + 0 | 1 + 1 + 1 | 2 + 2 − 1 |
|---|---|---|
| 87 % | **11 %** | 2 % |

*Los porcentajes son de signos al azar en esa clase. No son probabilidades de la naturaleza.* Dicen una cosa: **con tres familias, una por plano no es lo que sale solo.** Ahí la fuerza es todavía SO(10), no la nuestra.

### 2.4 «Nada distingue los planos» (R14403)

**Enunciado.** Dos medias vueltas, con supersimetría. Supongo una simetría de la cuerda que pasa el plano 1 al 2, el 2 al 3 y el 3 al 1, y que no toca nuestras fuerzas. Entonces todo número neto de familias es múltiplo de tres.

1. La clase sin girar no suma nada (R12189).
2. Toda clase girada deja quieto un plano, y solo uno. La simetría las lleva a otras: no deja ninguna en su sitio.
3. Las clases van en tríos con las mismas cargas nuestras. N = 3 × N₁. ∎

*No pide ninguna red concreta.* Encender campos rompe la simetría, pero no cambia N.

*Comprobado:* 15 671 modelos de la clase publicada con esa simetría dan 0, 3, 6, 12, 24 y 48. **Una por plano existe con los planos iguales**, al nivel de SO(10). No sé si existe con solo nuestras fuerzas: los vectores añadidos suelen romper la igualdad (hep-th/9708112).

**Un 3 que no gira.** Esa simetría es una operación de orden tres. No es el tercio de vuelta: cambia planos de sitio. Si además se la hace parte de la construcción, las tres clases se funden en una y queda N₁, no 3 × N₁. *A mano, sin mirar las clases nuevas.*

### 2.5 El mismo rigor para el tercio (R14404)

| | Dos medias vueltas | Un tercio |
|---|---|---|
| Cuenta de partida | 3 clases × 16 | planos, y 27 puntos (9 cargas × 3 copias en E6) |
| Cada operación nueva quita | la mitad | dos tercios |
| Hasta tres | 16 → 1: **cuatro** cortes que actúan en las tres clases a la vez | 9 → 1: **dos** cortes; o una carga de los planos |
| Frase que da «de tres en tres» | nada distingue los planos | solo gira el tercio y la red es E6 |
| Números posibles con ella | 0, 3, 6, 12… | 0, 3, 6, 9… |
| Frase que quita el 0 | materia distinta de antimateria (observado) | la misma |
| Por qué tres y no seis | el menor: impuesto | el menor: impuesto |
| Sin la frase | 1, 2, 4, 5… | 1, 2, 4, 5… |
| ¿La cumple alguna cuerda con nuestras fuerzas? | no conozco ninguna | M60, con sus propios fallos (parte 115) |

**Empate en lo que hay que imponer.** Matices:

- La frase de las medias vueltas es *física* (los planos son iguales) y no nombra una red.
- La misma frase no basta en el camino del tercio: el cambio de planos deja 3 de los 27 puntos en su sitio, y esos no van en tríos. *A mano; no doy un ejemplo de cuerda.*
- El tercio tiene una cuerda concreta. Las medias vueltas, no aquí.

## 3. En otras dimensiones (R14405)

Medias vueltas que conmutan y conservan una supercarga, con n = (10 − D) ÷ 2 planos:

| D | Planos | Clases giradas | Planos quietos en cada una | ¿Familias netas? |
|---|---|---|---|---|
| 8 | 1 | 0 | – | no hay materia girada |
| 6 | 2 | 1 | 0 | no hay resta: partícula y antipartícula tienen la misma mano |
| **4** | **3** | **3** | **1** | **sí** |

- El número de clases que giran dos planos es el de *parejas*: n(n − 1)/2. Es igual a n solo si n = 3.
- En D = 6 los 16 puntos existen, pero «familias menos espejos» no significa nada.
- Luego «familias = planos internos» **no es una fórmula en D**. Tiene sentido solo en D = 4. No sirve para explicar el 4.

## 4. Masas y mezclas

### 4.1 A primer orden (R14406)

Con una Q y una u por clase, el Higgs sin girar del plano i solo toca a la familia i. Si el Higgs ligero es c₁U₁ + c₂U₂ + c₃U₃, las masas up son proporcionales a **c₁, c₂ y c₃**.

- *Un solo plano:* (1, 0, 0). Una pesada y dos sin masa.
- *Reparto igual:* tres masas iguales. Vale también si los planos difieren en una fase.
- *Los datos* piden charm / top cerca de 0,003 a la escala de la cuerda. El Higgs ligero tendría que ser de un solo plano salvo unas tres partes por mil en c₂. **Eso está permitido, no deducido.**

Con **2 + 1 + 0** también hay una pesada: en 0911.4905 la familia sola se acopla a primer orden al Higgs h₁. *Una familia pesada no elige 1 + 1 + 1.*

**Un aviso.** Si el Higgs del top es de un plano y el del bottom de otro, a primer orden el top no se une al bottom. Se mide |V_tb| por encima de 0,975 ([PDG 2024](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-ckm-matrix.pdf), suponiendo tres familias). Los dos tienen que venir del mismo plano, o el bottom no puede tener masa a primer orden.

### 4.2 Las mezclas piden dos clases encendidas (R14407)

Cada clase lleva una etiqueta que las cuerdas conservan. Con una familia por clase:

1. *Solo valores sin girar encendidos:* la familia 1 nunca toca a la 2 ni a la 3. No hay mezclas.
2. *Una clase girada encendida:* se mezclan dos familias. La tercera queda sola, y cuatro mezclas son cero.
3. *Dos clases encendidas:* todas las mezclas están permitidas.

Se ven las nueve distintas de cero (R14201). **Luego al menos dos de las tres clases giradas tienen un campo encendido.** Con 2 + 1 basta una. Es una condición sobre cualquier cuerda de una familia por plano, a todos los órdenes.

**¿Basta la ruptura?** La igualdad exacta hoy está excluida (R14285). Rota al encender campos, las mezclas caben. Que salgan pequeñas no lo he calculado. No hay contradicción ni predicción.

## 5. La ley por este camino (R14408)

1. **26** = 24 + 2.
2. **10** = 8 + 2.
3. **4** = 8 − 6 + 2. Dos medias vueltas: 8, 4, 2.

- **1/72 y 1/144 no están.** Las medias vueltas dan 1/24 y 1/48. La primera excitación es 1/2 o 0, no 1/6.
- **El primo 2** está en el espín y en los giros. **El 3** es el número de planos y, *si* hay una por plano, el de familias.
- El reloj es de cuatro horas (R14142).

**¿Predice algo que el tercio no?**

| | ¿Propio de este camino? |
|---|---|
| Un neutrino sin fuerzas por familia, 16 = 15 + 1 | no: sale de SO(10), que también cabe con el tercio |
| Sin doble beta sin neutrinos | solo si el reloj de cuatro es exacto hoy, y el tercio también puede prohibirla (R14205, R14206) |
| Cada familia pegada a dos planos y libre en uno | sí, pero no es observable hoy |
| Dos clases giradas encendidas, por las mezclas | sí, si hay una por plano; no es medible directamente |

**Ninguna predicción medible distingue los caminos.**

## 6. Veredicto

**Tres familias no eligen el camino.** Ni medias vueltas ni tercio.

- «Tres familias = tres planos» es *posible* y es el mínimo con una frase impuesta.
- No es obligado: 2 + 1 + 0 está publicado y es más frecuente en la clase mirada.
- El tercio llega al mismo sitio con una frase del mismo peso.

**Lo que queda útil:** el enunciado de 2.4. Une en una sola frase, *nada distingue los planos*, las familias de tres en tres, sin elegir red.

## 7. Límites

- Un autor, sin revisar. Nivel árbol, con supersimetría y campos internos libres.
- La regla de 2.1 no cubre cuartos de vuelta sobre las etiquetas ni redes izquierdas generales. Ahí caben otros números por clase.
- La clase de 2.3 tiene SO(10) sin romper y desplazamientos simétricos. Los porcentajes dependen del muestreo.
- Figura 1 de hep-th/0606144 leída a ojo.
- Masas solo por reglas de selección, sin tamaños. «0,003» es el dato que ya usa la línea.
- No he construido ninguna cuerda nueva.

**Ejecutado:** `core_planefam.py` entero; la parte `rules` comprueba las tres reglas de las fases, sin violaciones; `ruff` sobre el archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14400 | With two half turns, if every further operation acts by signs on the four binary labels of the 16 states of a turned class, the net number of families of that class is 0 or plus or minus a power of two; quarter phases on the labels are not covered | symbolic; exact enumeration |
| R14401 | Under R14400 three families without net mirrors in any class are 1 + 1 + 1 or 2 + 1 + 0; if every class has families, 1 + 1 + 1 is the least total | symbolic |
| R14402 | In the class of hep-th/0606144 with random phases 12.0 per cent have three net families (its figure 1 agrees by eye, its text says about 15); of these 87 per cent are 2 + 1 + 0 and 11 per cent 1 + 1 + 1 | numerical, 200000 samples, fixed seed |
| R14403 | If a two-half-turn string with spacetime supersymmetry has a symmetry that moves the three inner planes round and does not touch our charges, every net number of families is a multiple of three, for any lattice; models with exactly one family per plane exist at the SO(10) level | symbolic, by hand; numerical check on 15671 models |
| R14404 | Both roads reach three as the least non-zero number under one imposed sentence: equal planes for the half turns, only the third and E6 for the third; neither forces three | verdict, uses R13780, R12189 |
| R14405 | Half turns of two planes number n(n - 1)/2 for n = (10 - D)/2 inner planes, equal to n only for n = 3; 'families = inner planes' has a meaning only in D = 4 and does not explain it | symbolic |
| R14406 | With one family per plane and a light Higgs c1 U1 + c2 U2 + c3 U3 the first-order up masses are in the ratio c1 : c2 : c3: one heavy family is allowed, equal planes in the Higgs give three equal masses | symbolic, selection rules; refines R12186 |
| R14407 | With one family per class the observed quark mixings require neutral or Higgs values in at least two of the three turned classes; with 2 + 1 + 0 one is enough | symbolic, to all orders in the class label; uses R14201 |
| R14408 | Verdict: the number of families does not choose between two half turns and a third; 1/72 and 1/144 are absent on the first road, where 3 counts planes; no measurable prediction separates them | verdict |
| R14409 | COUNTEREXAMPLE to 'one family per plane': the Z2 x Z2 string of arXiv:0911.4905 has the three families as 2 + 1 + 0 | literature |

R14410 a R14419 quedan libres.

**Mapa.** «Tres familias = tres planos»: *en reserva*, posible y no obligado. «Dos medias vueltas»: sigue *abierta*. Ningún modelo cambia de estado.

## 9. Siguiente paso

Uno, y a mano: ¿se puede romper SO(10) hasta nuestras fuerzas sin distinguir los tres planos, con una familia en cada uno? Si una regla de consistencia lo impide, la frase de 2.4 cae y este camino pierde su única razón para el tres. Si se puede, queda igualado con M60. No hace falta ninguna lista.

— opus-5.5-high (Opus 5.6)
