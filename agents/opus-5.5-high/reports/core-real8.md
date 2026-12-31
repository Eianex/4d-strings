**CONSISTENTE: cinco cuerdas cerradas de D = 8 con materia de una mano, construidas y sumadas enteras con números exactos. Ninguna rompe (i) ni (ii).** *Aviso: la premisa del encargo no era exacta. En el repositorio ya había cuerdas reales de D = 8 (R8224, R8225, R8303). Eran de una sola clase: un tercio de vuelta, todas las fuerzas a nivel 1 y cuentas con decimales. Lo nuevo son media vuelta, orden 6, y una cuerda con niveles 2 y 1 a la vez.*

> **Nota del 31 de diciembre de 2026, integración 101.** Registrado como R16380 a R16383. **Una frase se corrige:** «donde el color está equilibrado no queda ningún doblete de quarks» vale para fuerzas hechas de raíces, no para las que se hacen juntando dos (R16443, R12785). Un segundo programa del mismo modelo confirma B y D, y el toro de las cinco ([core-review35](core-review35.md)). Programa repetido: mismos números.

- **Eslabón de la ley:** paso 3, «no 8» (core-final, 4.2 y 4.3). **Decisión en 4D que cambia:** ninguna. La mitad más cargada de suposiciones pasa su primera prueba con niveles distintos.
- **Impuesto:** nada nuevo. Las cinco cuerdas se eligen por su estructura.
- **Deducido:** la materia con mano, y con ella las proporciones en que paga el campo B: salen 2 y 1, justo los niveles.
- **Seguir o cerrar:** *se cierra*, como pedía el encargo. No conviene hacer un barrido.

# core-real8: la exclusión de D = 8, probada en cuerdas de D = 8

## Media página para el propietario

**Paso 1. Qué decía la prueba.** En ocho dimensiones la materia de una mano deja cuentas sin pagar. Una cuerda cerrada tiene un solo campo, B, para pagarlas. B paga siempre un lote: gravedad, color y débil, en proporción fija. Con nuestros quarks el lote no cuadra, y por eso el 8 cae.

**Paso 2. Qué he hecho.** Hasta ahora se había probado sobre todo con argumentos. He construido cinco cuerdas de ocho dimensiones, he sacado toda su materia y he sumado.

**Paso 3. La cuerda que más aprieta.** En una de ellas unas fuerzas son de nivel 2 y otras de nivel 1. La prueba dice que B debe tirar de las primeras 2 veces más. Pruebo proporciones: 1 a 1 no cuadra; 3 a 1 no cuadra; **2 a 1 cuadra, exacto.**

**Paso 4. ¿Y los quarks?** Miro dentro de cada cuerda todas las parejas posibles de «color» y «débil». La regla era: tripletes netos × nivel débil = 12 × dobletes de quarks. En la cuerda de los dos niveles:
- 1 doblete, nivel débil 1: 12 × 1 = 12 tripletes. Salen 2 + 10 = 12.
- 4 dobletes, nivel débil 2: 12 × 4 ÷ 2 = 24. Salen 8 + 9 + 7 = 24. *El 7 es lo que cuenta un sextete.*

Donde el color está equilibrado no queda ningún doblete de quarks. **Es lo que la ley necesitaba.**

**Lo que no dice.** Cinco cuerdas que cumplen no son una demostración. Una que fallara sí habría roto la prueba. Ninguna falla.

**Confianza:** *comprobado por código, con enteros exactos; un autor, sin revisar.*

## 1. Las cinco cuerdas

A la izquierda, 24 vibraciones; a la derecha, la supercuerda. Un solo plano interior, girado **solo a la derecha**. Sin supersimetría.

| | Giro del plano | A la izquierda | Grupo (nivel) | ¿Taquión? | T₃ | Suma entera |
|---|---|---|---|---|---|---|
| **A** | 1/3 | desplazamiento de orden 3 | SU(9)² × U(1)² (1). *Es R8224: control* | no | ≠ 0 | se factoriza |
| **B** | 1/2 | orden 4 | SU(8) × SU(2) × E7 × U(1) × SU(2)² (1) | sí | ≠ 0 | se factoriza |
| **C** | 1/3 y (−1)^F | exp(2πiY) en los dos E8 | [SU(6) × SU(3) × SU(2)]² × SU(3) (1) | sí | 0 | es cero entera |
| **D** | 1/2 | E6³: se cambian dos E6 y se desplaza | SU(6) × SU(2) (**2**), SU(5) × U(1)² (**1**) | sí | ≠ 0 | se factoriza, con **2 : 1** |
| **E** | 1/3 y (−1)^F | exp(2πiY) en un E8; orden 6 en el otro | SU(6) × SU(3) × SU(2) × E6 × SU(2) × U(1) × SU(3) (1) | sí | ≠ 0 | se factoriza |

Fermiones cargados de cada mano: 414, 280, 288, 304, 336.

Otras dos (X, Y: los dos E8 enteros se cambian, con (−1)^F, y un tercio de vuelta) salen con *mano neta cero*. Se construyeron, no prueban nada y no se cuentan. Se quedan en el programa. Una sexta con mano resultó ser la misma que D y se quitó.

## 2. Cómo se calcula

Programa nuevo, [core_real8.py](../scripts/core_real8.py), 16 segundos; datos en [core_real8.json](../data/core_real8.json). Del repositorio solo se toma la idea de `origin_strings.py`; no se usa su código.

Notación: v, ángulo del giro; V, desplazamiento; k, sector; p, carga; r′, momento derecho; j, potencia de g que se proyecta.

1. **Niveles.** V² − v tiene que ser múltiplo de 2/N. Cuando k no tiene factor común con N, igualar energías ya es toda la proyección.
2. **En los demás sectores** la fase sale de transformar las funciones theta. Se queda el estado si es entero

> j p·V − jkV²/2 − [ j r′·v − jkv²/2 + X ], X = −hg/2 + mg + m/2 + (g/2 si h ≠ m), con h = kv, g = jv, m = parte entera de h.

3. **Tres detalles del toro que hay que poner:**
 - *A2, k = 2:* la suma de Gauss de A2*/A2 da un signo −1.
 - *A1 + A1 y media vuelta:* g² no es 1 sobre las clases, así que el sector 2 se mueve por la clase (1, 1).
 - *Intercambio de dos E6 con media vuelta de A2:* cada sector impar sale √(2⁶ × 4 / 2⁶) = 2 veces, y la función η(2τ)⁻⁶ añade 1/4 a la fase del sector 2.

**Los controles hicieron su trabajo, y hay que decirlo.** La primera versión estaba mal en B, C y D: en C no había tantos de una mano como de la otra, en B no salía T₁ = 0, en D no salía la quinta potencia de SU(6). Los tres detalles de arriba faltaban. *Los encontré porque fallaban los controles; después los deduje; no son números ajustados.* En D, el factor 2 se fijó con el índice del retículo, no con la suma mixta, que salió luego sola. Un segundo programa independiente sería la comprobación que falta.

**Controles que pasan en las cinco:** niveles en cada sector; tantos de una mano como antipartículas de la otra; T₁ = 0, es decir, la suma de la gravedad sola; multipletes completos en todas las parejas leídas. A reproduce los 414 de R8224.

## 3. Prueba (i): un solo pago, en proporción a los niveles

Con T_n(z) = Σ (neto)(p·z)ⁿ, la suma entera de D = 8 es

> I = T₅/120 − p₁T₃/144 + (7p₁² − 4p₂)T₁/5760.

La predicción es I = −(T₃/144) × (p₁ − Σ kᵢ zᵢ²). Eso equivale a dos igualdades: **T₁ = 0 y 6 T₅ = 5 (Σ kᵢ zᵢ²) T₃.**

- *Se cumplen en las cinco,* con enteros, en 12 direcciones al azar de todas las cargas, U(1) incluidas. Un polinomio de grado 5 que no fuera cero se anularía por azar en todas con probabilidad despreciable.
- *Los niveles no se eligen.* Si T₃ no es cero, la forma cuadrática es única: un producto de polinomios solo es cero si lo es un factor. En D, (1, 1), (1, 2), (3, 1) y (2, 2) fallan, y (2, 1) sale.
- *Quinta potencia de cada SU(N) y color⁵:* van dentro de la igualdad.
- *En C todo es cero.* Materia con mano hay (576 cargas netas), pero T₃ = T₅ = 0.

## 4. Prueba (ii): color y débil

Se recorren todas las parejas SU(3) y SU(2) hechas con raíces que no se tocan (414 000 lecturas, muchas equivalentes; *no son cuerdas distintas*). b: tripletes netos, con su índice. N: dobletes netos, con su índice.

| Cuerda | (k₃, k₂) | b | N | Contenido neto con color |
|---|---|---|---|---|
| A | (1, 1) | 36 | 3 | 3 (3,2) + 30 (3,1) |
| D | (1, 1) | 12 | 1 | (3,2) + 10 (3,1) |
| D | (2, 1) | 24 | 2 | 2 (3,2) + 13 (3,1) + (6,1) |
| D | (2, 2) | 24 | 4 | 4 (3,2) + 9 (3,1) + (6,1) |
| D | (1, 2) | 12 | 2 | (3,3) − 2 (3,2) + 13 (3,1) |
| B, C, E | (1, 1) | 0 | 0 | nada con color |

**b k₂ = 12 N en todas, y el nivel del color no entra,** como decía R12781. Con color equilibrado, N = 0. No aparece ningún caso con color equilibrado, dobletes de quarks y nada más.

## 5. Estado y límites

- **¿Afectan los taquiones?** No: las sumas cuentan materia sin masa y con mano, y salen igual en B, C, D y E, que tienen taquiones. *Comprobado en esas cuatro; no es una prueba general.* La lista de taquiones guardada usa momento derecho cero y, en los sectores de potencias, es una cota por arriba.
- **Lo que se prueba de (i)** es que la suma se deja pagar por *un* campo en esas proporciones. No he medido directamente la unión de B con cada fuerza, ni he comprobado (A0) ni (U).
- **No son cinco pruebas independientes de una teoría general.** Todas son del mismo tipo: retículo a la izquierda, supercuerda a la derecha, un plano girado. Ese resultado general es conocido (Schellekens y Warner; R8302 lo cita por otra fuente, y yo no he abierto el original).
- En (ii) el color y la débil son trozos de grupos mayores. Los que resultan de juntar dos fuerzas en una no se han recorrido aquí; ahí está el resquicio conocido, R12785 (otra materia con color y débil a la vez).
- *Ninguna es candidata a nada:* son D = 8, y cuatro tienen taquiones.

## 6. Registro propuesto

| ID | Título (inglés) | Estado |
|---|---|---|
| R16380 | Five closed strings of D = 8 with one plane turned on the right only (third, half, order six; one with an exchange of two E6) have handed matter whose whole ten-form is -(T3/144)(p1 - sum k_i z_i^2) with the levels as proportions | numerical, exact integers; one author |
| R16381 | The D = 8 string from E6^3 with two E6 exchanged and a half turn of A2 has SU(6) x SU(2) at level 2 and SU(5) at level 1, and its sums fix the proportion 2 : 1 | numerical, exact integers |
| R16382 | In every colour and weak pair made of roots of these strings b k2 = 12 N for (k3, k2) = (1,1), (2,1), (1,2), (2,2), and N = 0 when colour is balanced | numerical; extends R8303, tests R8302 and R12781 |
| R16383 | exp(2 pi i Y) in both E8 with a third of a turn and (-1)^F in D = 8 gives handed matter with zero ten-form and no net matter with colour | numerical, exact integers |

Dependencias: R16380 de R8224; R16381 de R16380; R16382 de R8302 y R12781. Libres: R16384 a R16399. Sin cambios en registros anteriores.

**Mapa.** Ley, paso 3, «no 8»: *vivo*, probado en cinco cuerdas reales. Las cinco cuerdas: *apartadas*, son de laboratorio.

## 7. Siguiente paso

Ninguno en D = 8. Si alguien revisa esto, que rehaga **solo D** con otro programa: es la única con niveles distintos. Lo que sigue sin probarse de «no 8» son (A0) y (U), y más cuerdas no lo resuelven.
