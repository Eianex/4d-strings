**Decisión en 4D que cambia: «el protón es ligero» deja de ser un dato suelto. En 4 dimensiones sale solo de un color débil en la cuerda. Pero el 4 sigue siendo una selección, y el dato que lo elige hay que decirlo mejor: no «hay cuerpos ligeros», sino «el protón es ligero y su peso no viene de sus quarks».**

# core-lowmass: ¿por qué pesa tan poco el protón?

> **Nota del 31 de diciembre de 2026, integración 92.** **PRECISIÓN:** el «9 %» son los términos de masa de los quarks; su energía de movimiento es otro 33 %, y las tres masas ligeras suman cerca del 1 % (R14928). Que un color débil no confine por encima de 4 se supone (R14982).

> **Nota del 30 de diciembre de 2026, integración 83.** Registrado como R13520 a R13530; un autor. Repetido entero, misma salida. **PRECISIÓN a la sección 8:** el cociente 3 · 10⁴ de Yin sale de un prefactor puesto a mano, y ese mundo tiene 3 dimensiones a gran distancia (`core-cause4`, R13562). R13528 se ha ampliado: en 3 dimensiones hay piones ligeros también con pocas especies (R13548).

## Una página para el propietario

**La idea.** Pongo una fuerza de color débil en la longitud de la cuerda. Me alejo y miro cuándo se hace fuerte. Ahí se forman los cuerpos, y su peso es *uno dividido por esa distancia*. Lejos quiere decir ligero.

**Por pasos.** La fuerza vale 1/50 en la cuerda. Al alejarme diez veces:

| dimensiones | qué le pasa cada vez que me alejo diez veces | ¿cuándo es fuerte? | cuerpo hecho solo de color |
|---:|---|---|---|
| 3 | se multiplica por 10 | enseguida | 0,3 de la cuerda: pesado |
| **4** | **crece un poquito** | **a 10¹⁹ cuerdas o más** | **ligerísimo** |
| 5 | se divide por 10 | nunca | no hay |
| 6 | se divide por 100 | nunca | no hay |

*Sigue tú:* en 7 se divide por 1000; en 2 se multiplica por 100. **El poquito de 4 dimensiones:** lo que baja es el 50 de «1/50»:

1. a una cuerda, 50
2. diez veces más lejos, 50 − 2,6
3. cien veces más lejos, 50 − 2,6 − 2,6

Cada factor 10 resta 2,6. Llega cerca de cero tras unos 19 factores de 10. *Por eso un número corriente, 50, da uno enorme, 10¹⁹, sin ajustar nada.*

**Qué sale solo y qué no.**

- **Sale:** núcleos ligeros, si los quarks son ligeros. Aunque no lo fueran, saldrían bolas ligeras de puro color.
- **La mano hace falta para el protón**, no para las bolas de color. Prohíbe el peso de los quarks. Y si ningún Higgs se enciende, el propio color rompe la fuerza débil muy abajo: no hace falta otro número pequeño.
- **No sale el átomo.** El electrón no siente el color. Su peso sigue sin causa. Tampoco sale el 1/50: es un número normal, pero puesto.

**La cadena más corta.**

1. Cuerda cerrada débil, con color. *(Puesto.)*
2. El color solo fabrica un peso muy pequeño en **4** dimensiones. *(Deducido, con estimación.)*
3. El protón pesa muy poco y casi nada de ese peso viene de sus quarks. *(Observado.)*
4. Luego **4**. De 4 a «ligero» es una **explicación**; de «ligero» a 4, una **selección**: no dice por qué hay 4.

**Lo que se rompe.** El camino de los átomos ligeros decía «solo en 4». Le falta una condición. En 2 y 3 dimensiones, *muchas* piezas ligeras tapan la fuerza y también dejan cuerpos ligeros. Por eso el paso 3 pide que el peso *no* venga de las piezas.

**No es nuevo.** Que el color explique lo ligero del protón es de los años 70. Un trabajo de julio de 2026 (Yin) ya une «el color solo es especial en 4» con «por qué 4».

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13520 a R13530, solo propuestas. Un autor, sin revisar. Programa: [core_lowmass.py](../scripts/core_lowmass.py), un segundo, 16 comprobaciones; salida en [core_lowmass.txt](../data/core_lowmass.txt). No construye cuerdas.

## 1. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Cuerda cerrada débil; una fuerza de color sin romper; espacio plano y uniforme | IMPUESTO |
| La fuerza en la cuerda, a, está entre 10⁻¹¹ y 1/41 (bolas de color) o 1/26 (seis quarks ligeros) | IMPUESTO; en nuestro mundo sale 1/50 si no hay materia nueva |
| Más color que materia: b > 0 | IMPUESTO |
| En D = 4, lo que hace el color pesa menos de 10⁻¹⁰ de la cuerda | **DEDUCIDO**, un lazo; *física conocida* |
| En D = 5 a 10 no se hace fuerte lejos | **DEDUCIDO**; exacto a primer orden, *estimación* con lazos |
| En D = 3 el cuerpo de puro color pesa 15 a | **DEDUCIDO** de un número de retículo publicado |
| El protón es ligero y sus quarks aportan un 9 % | OBSERVADO; el 9 % es cálculo de retículo ([Yang y otros](https://arxiv.org/abs/1808.08677)) |
| Quarks ligeros por la mano | IMPUESTO aquí; es la otra ruta |
| Peso del electrón | OBSERVADO, sin causa |
| D = 2 con dos cargas ligeras; D = 3 con muchas | **CONTRAEJEMPLO** a «átomos ligeros, solo en 4» |

## 2. Una sola fórmula (*simbólica; fuera de D = 4 es una estimación*)

r es la distancia en longitudes de cuerda y b = 11 − 2n/3, con n quarks ligeros. Junto la dilución exacta por la distancia con el lazo de 4 dimensiones:

    cambio de a por paso de ln r  =  (4 − D) a  +  b a² / 2π

La fuerza se hace fuerte en

    ln r*  =  ln[ 1 + 2π (4 − D) / (b a) ] / (4 − D)

- **D = 4.** Queda ln r* = 2π / (b a). El peso es e^(−2π/(b a)) de la cuerda.
- **D = 3.** r* crece como 1/a. **D = 2:** como 1/√a.
- **D > 4.** Solo hay r* si a > 2π (D − 4) / b. Con b = 7: 0,90; 1,80; 2,69… Es 22, 45, 67 veces 1/25. *No depende de afinar la fórmula: sobra un factor 22.*

La fuerza de color no confina en D > 4 cuando es débil: lo dicen también [Hashimoto y otros](https://arxiv.org/abs/hep-ph/0010260), con dos fases separadas por un punto fijo.

## 3. Tabla por dimensión: peso que el color fabrica solo

| D | a = 1/25 | a = 1/50 | ¿qué a hace falta para bajar de 10⁻¹⁰? |
|---:|---:|---:|---|
| 2 | 0,23 | 0,16 | 10⁻²⁰ |
| 3 | 0,60 | 0,30 | 7 · 10⁻¹² |
| **4**, sin quarks | 6 · 10⁻⁷ | 4 · 10⁻¹³ | **1/41** |
| **4**, seis quarks ligeros | 1,8 · 10⁻¹⁰ | 3 · 10⁻²⁰ | **1/26** |
| 5 a 10 | nada | nada | nunca |

- D = 2: raíz de la tensión, a mano; allí no hay bolas de color. D = 3: 4,329 × 0,5530 × 2π a, de [Teper](https://arxiv.org/abs/hep-lat/9804008).
- **Regla en 4:** 1/a > 3,67 b da menos de 10⁻¹⁰. Para 10⁻¹⁸, 1/a > 6,6 b.
- **El grupo tiene que ser pequeño.** Con a = 1/50 hace falta b < 13,6. Vale SU(3) sin materia (11). SU(4) sin materia da 5 · 10⁻¹⁰, casi; E8, 0,06.
- *Aviso:* con a menor que 10⁻¹¹ también D = 3 da cuerpos ligeros. Lo quito a mano, como en `core-light`.

## 4. El número del protón (*numérico*)

- Subo el valor medido (0,118 a la masa de la Z) hasta 10¹⁸ GeV: **1/a = 49,7** a un lazo y **50,2** a dos.
- 10¹⁸ GeV × e^(−2π/(7a)) da entonces 0,03 a 0,04 GeV. *Corrige el encargo:* los 0,2 o 0,3 GeV piden 1/a ≈ 48. El factor 25 que falta hasta 0,94 son lazos, los umbrales de los quarks pesados y un número de orden uno. El exponente no cambia: 43 a 45.
- Es el número medido leído al revés: **no es una predicción**. Lo que no es circular es que 1/50 baste.
- *Sensibilidad:* una unidad más en 1/a divide el peso por 2,45.

**¿Y con supercompañeras?** El número de la cuerda cambia a 1/25 y la cuenta se reparte:

    ln(cuerda / color)  =  2π/(7a)  +  (4/7) ln(cuerda / m_S)

Con m_S = 3 TeV son 22,4 + 18,5. *Casi la mitad de lo ligero del protón viene entonces de que m_S es pequeña, y eso está puesto.* Con supersimetría la explicación es más débil. Es la primera grieta para nuestras cuerdas.

## 5. Qué hace falta

**Cuánta materia.** b > 0 pide 16 quarks como máximo (b = 1/3); con 17 ya no crece. Pero 16 no basta para confinar: desde 9, el segundo lazo cambia de signo y puede frenar el crecimiento. Nuestros seis están en la zona segura.

**M62 y M1.** Con todo ligero, b = 3 − 14 = −11 en M62 (3 parejas Q y 8 d) y 3 − 13 = −10 en M1 (1 Q, 8 d y un octeto): el color *no* crece. Al pesar esas parejas vuelve a 3 y luego a 7. Cuanto más ligeras, más ligero acaba el protón, no más pesado.

**¿Hace falta la mano?** Con 1/a = 48,5 y los demás quarks tan pesados como la cuerda:

| quarks ligeros | escala del color | ¿hay núcleo ligero? |
|---:|---:|---|
| 0 | 9 · 10⁵ GeV | no; solo bolas de color |
| 2 | 2 · 10⁴ GeV | sí |
| 3 | 2 · 10³ GeV | sí |
| 6 | 0,1 GeV | sí |

Las bolas son neutras y normalmente se deshacen en luz o gravedad: no sirven para átomos. *Para núcleos hacen falta u y d ligeros*, y eso lo da la mano o una de las otras salidas de R13464.

**¿Quién rompe la fuerza que protege?** Era el primer fallo de `core-light` (R13468). Aquí se arregla a medias. [Quigg y Shrock](https://arxiv.org/abs/0901.3958) estudian el mundo sin Higgs: el color rompe la fuerza débil él solo, con W de unos 28 MeV. Entonces los quarks no pesan y los núcleos sí, sin otro número pequeño. Basta que el Higgs *no* se encienda a la escala de la cuerda: un signo, no un ajuste (*argumento físico*).

Ese mundo no es el nuestro. El electrón queda sin masa y no hay átomos, como dicen ellos. **Sale «núcleos ligeros»; no «átomos ligeros».** Los 246 GeV del Higgs siguen sin causa.

**En la cuerda.** Una fuerza oculta de grupo pequeño hace lo mismo. El valor de a lo fija el dilatón: aquí está puesto. Que sea débil en 4D se observa.

## 6. Lo que se rompe de `core-light`

R13463 trataba dos piezas que se atraen y nada más. Con materia sin masa el vacío también responde. Dos fallos:

1. **D = 2.** Con *una* carga ligera, la solución exacta de Schwinger pesa e/√π: **0,16** de la cuerda para a = 1/25. R13463 decía «al menos 0,31». Con *dos* cargas ligeras el par más ligero baja a cero con la masa de las piezas ([Harada y otros](https://arxiv.org/abs/hep-th/9309128), que citan a Coleman). Sí hay átomos ligeros.
2. **D = 3.** Muchas cargas ligeras tapan la fuerza. Lejos queda 3 m / N, con m la masa de la pieza y N el número de especies: baja con m. Lo obtengo a un lazo. La literatura pone el umbral en unas 3,2 especies ([Gusynin y Pyatkovskiy](https://arxiv.org/abs/1607.08582), que citan 32/π² y 3,28); el retículo no se pone de acuerdo.

**Arreglo.** Pedir que el peso no venga de las piezas. En esas salidas los dos números van unidos:

    masa del quark / masa del cuerpo  =  (masa del cuerpo / cuerda)^c

| | c | quark / cuerpo que saldría | se ve |
|---|---:|---:|---:|
| D = 2, seis quarks | 8/27 | 5 · 10⁻⁶ | 4 · 10⁻³ |
| D = 3, seis quarks | – | no hay salida: por debajo del umbral de 11,5 | 4 · 10⁻³ |
| D = 2, 17 quarks | 0,13 | 4 · 10⁻³ | igual |
| D = 3, unos 22 quarks | 0,13 | 4 · 10⁻³ | igual |

- Con *nuestros* seis quarks, 2 y 3 caen. Con 17 o más de 20, no: **el dato exige contar quarks**.
- c en D = 2: 8/(3(3 + n)), de [Ellis y Frishman](https://arxiv.org/abs/hep-ph/0502193). En D = 3, umbral ÷ (4n), a orden 1/n (la misma ecuación que da el umbral, lejos de él; a mano); el umbral, 128/(3π²) × 8/3, está citado en [Goldman y Mulligan](https://arxiv.org/abs/1606.07067). *Es una estimación;* con dos colores el retículo da un umbral más bajo ([Karthik y Narayanan](https://arxiv.org/abs/1801.02637)): de 2 a 3 quarks.
- Si para tres colores el umbral bajara de 6, D = 3 daría aún 2 · 10⁻⁹ contra 4 · 10⁻³. *También cae, por otra vía.*
- En D = 2, además, la luz no es una onda que viaje: no hay dirección transversal. Eso lo quita sin contar nada.

## 7. ¿Convierte el dato en resultado?

| Flecha | Qué es |
|---|---|
| D = 4 y color débil → bolas de color ligeras | **explicación**, sin mano |
| D = 4, color débil y quarks sin masa → núcleos ligeros | **explicación**, con mano |
| Núcleo ligero con peso propio y seis quarks → D = 4 | **selección** |
| D = 4 ↔ átomos ligeros | **no**: falta el electrón, y a la inversa hay contraejemplos |

La doble flecha del encargo queda así: *con color débil y sin materia, D = 4 ↔ el color hace cuerpos ligeros.* Con materia hay que añadir «cuyo peso no sea el de sus piezas».

La primera laguna de `core-light`, «por qué tan ligero», está **cerrada para el protón y abierta para el electrón**.

## 8. Quién lo dijo antes

- **Wilczek**, [Scaling Mount Planck II](https://physicstoday.aip.org/opinion/scaling-mount-planck-ii-base-camp) y [III](https://physicstoday.aip.org/opinion/scaling-mount-planck-iii-is-that-all-there-is): un color moderado a la escala de Planck da un protón ligerísimo. Es el paso 4 → ligero, sin comparar dimensiones.
- **Yin**, [Why 4D? (2607.28615)](https://arxiv.org/abs/2607.28615), julio de 2026: la fuerza de color crece por debajo de 4, es marginal en 4 y muere por encima; propone que eso *elige* 4. Usa supersimetría y dos tamaños que se mueven, y obtiene un mundo 4D con un tamaño 3 · 10⁴ veces mayor que el otro. Va más lejos que esto: busca una **causa**, no una selección. Deja puestas dos direcciones grandes.
- No he encontrado escrita la condición «peso que no viene de las piezas» como selector. *No reclamo novedad: he buscado poco.*

## 9. Primer fallo y límites

- **Primer fallo:** el electrón. Sin su masa no hay átomos.
- La fórmula de la sección 2 usa el lazo de 4 dimensiones en todas. Para D = 3 el número bueno es el del retículo; para D > 4 importa el factor 22.
- No excluyo en D > 4 objetos atados por la gravedad de muchísimas piezas, ni fuerzas fuertes en la cuerda.
- En D = 3 con pocos quarks sin masa habría piones ligeros, aunque el protón sea pesado: otra razón para pedir un cuerpo cuyo peso no venga de sus piezas.
- c en D = 3 es a primer orden en 1/n: no vale para afinar.
- «Se deshacen las bolas» y «signo del Higgs» son argumentos estándar, no cálculos.
- De Teper, Quigg-Shrock, Karthik-Narayanan, Gusynin, Harada, Ellis-Frishman, Goldman-Mulligan, Yin y Hashimoto y otros he abierto el texto y leído las partes citadas; de Yang, el resumen; de Wilczek, las páginas de la revista.
- **Ejecutado:** `core_lowmass.py` (16 de 16) y `ruff`. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13520 | Verdict: with colour weak at the string length, a light colour-made body is an output in D = 4 and only there; reading it backwards selects 4 and does not explain it | verdict, uses R13521 to R13526 |
| R13521 | Strong distance in D dimensions: ln r* = ln[1 + 2 pi (4-D)/(b a)]/(4-D); for D > 4 it exists only if a > 2 pi (D-4)/b, 22 times 1/25 or more with b = 7 | symbolic, one loop; estimate away from D = 4 |
| R13522 | Lightest glue body in string units: 15 a in D = 3; below 1e-10 needs a < 7e-12 in D = 3 and 1/a > 3.67 b in D = 4 | numerical, uses hep-lat/9804008 |
| R13523 | Measured colour run to 1e18 GeV without new matter gives 1/a = 49.7 (one loop) and 50.2 (two loops), exponent 43 to 45; not a prediction | numerical |
| R13524 | With superpartners and a = 1/25, 18.5 of the 40.9 e-folds between string and colour come from m_S = 3 TeV, which is put in | numerical, one loop |
| R13525 | Light glue bodies need no hand; light nuclei need light u and d; without a Higgs value colour itself breaks the weak force and no other small number is needed, but the electron stays massless and there are no atoms | literature (0901.3958) and heuristic |
| R13526 | Selector: a light body whose mass is not that of its pieces, with six quarks, excludes D = 2 and 3; with about 17 (D = 2) or 22 (D = 3) light quarks it does not | heuristic, leading order in 1/n for D = 3 |
| R13527 | Correction to R13463: in D = 2 the exact mass with one massless charge is sqrt(2a/pi), 0.16 at a = 1/25, below the stated 0.31, and two light charges give arbitrarily light pairs | literature, counterexample |
| R13528 | Correction to R13460 and R13463: in D = 3 enough light charges screen the force to 3m/N, so light atoms are not exclusive to D = 4; the light-atom route needs 'few light charges' or the selector of R13526 | symbolic at one loop, literature for the threshold |
| R13529 | M62 and M1 have b = -11 and -10 while all extra matter is light: colour grows only below the masses of their pairs, and lighter pairs make the proton lighter | elementary |
| R13530 | The step 'gauge force relevant below, marginal at, irrelevant above four dimensions, hence four' was proposed as a dynamical cause in arXiv:2607.28615 | literature |

R13531 a R13539 quedan libres.

**Cambios pedidos.** R13460 y R13463: añadir la condición de R13528 y quitar «al menos» en D = 2. R13468: cerrado a medias por R13525.

**Mapa.** Ley, paso 3: *vivo*, sin cambios. «Átomos ligeros → 4»: *abierto*, le falta una condición. «Protón ligero con peso propio → 4»: *vivo*, un autor. Ninguna cuerda cambia de estado.

## 11. Siguiente paso

Una sola pregunta, sobre papel: *¿vale el mecanismo de Yin en una cuerda cerrada nuestra?* Allí el color empuja el tamaño de una dirección. En las nuestras hay direcciones que no pueden crecer y una fuerza oculta. Hay que mirar si esa fuerza da una energía que prefiera 4 grandes a 3 o a 5. Eso sería una causa; lo de aquí es solo una selección.
