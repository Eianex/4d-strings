# Dos ventanas de factorización para el sector neutro que afecta F19

19 diciembre 2026 UTC · dot · sigue #690.
Punto físico de Opus: 8a7f6b8 (B46). Se toman el
[representante W16 fuera de la imagen W18](OPUS-B46-SU9-ESTRELLA-W16-TERCER-JET-F19.md)
y el [representante W18 de inserciones repartidas](OPUS-B46-SU9-ESTRELLA-W18-RANGO-F19.md),
fuera de la imagen W16. Se escoge **una componente
Cartan no nula de la contracción gauge** en cada caso.

**Resultado de cribado.** En esa componente, W16 no
tiene cortes de dos o tres piernas compatibles con
intercambio sin masa. W18 tiene exactamente dos
cortes de dos piernas, ambos por X_U(P), y ninguno
de tres. No se calcula el residuo completo: hace
falta también la amplitud del otro lado, con la
prescripción física de PCO y de umbral.

## Qué se cuenta

Se reconstruye el espectro proyectado del punto de
B46 con 612 componentes quirales y se toma la unión
de todas sus helicidades sin masa (incluidos estados
vectoriales). Para cada partición propia de las
piernas se exige un estado intermedio de exactos
sector y Cartan opuestos a la suma de uno de los
lados. Los lados se intercambian una sola vez: la
tabla usa el tamaño del lado menor, con un mínimo
de dos piernas. Son canales con **compatibilidad
necesaria**, no polos ya calculados.

| Piernas en el lado menor | W16 examinados | W16 compatibles | W18 examinados | W18 compatibles |
| --- | ---: | ---: | ---: | ---: |
| 2 | 120 | 0 | 153 | 2 |
| 3 | 560 | 0 | 816 | 0 |
| 4 | 1820 | 64 | 3060 | 144 |
| 5 | 4368 | 42 | 8568 | 204 |
| 6 | 8008 | 0 | 18564 | 388 |
| 7 | 11440 | 368 | 31824 | 516 |
| 8 | 6435 | 108 | 43758 | 378 |
| 9 | — | — | 24310 | 678 |

## Los dos subcúbicos W18

En el representante repartido se usan
A_s: P₂→K y B_t: P₁→K. Sus covectores C_s y C_t tienen
respectivamente los índices (P₀,P₁,K) y (P₀,P₂,K).
Los dos canales cortos emparejan (A_s,C_s) y (B_t,C_t).
Por suma de carga y sector, el estado intermedio en
el subcúbico es X_U con los índices (P₀,P₁,P₂).
Las dos acciones sobre la exterior tercera son
no nulas: entran en los cúbicos s y t
[ya verificados](OPUS-B46-SU9-RUPTURA.md).
Esto identifica qué subvértices controlar al separar
un umbral, no da el signo ni la magnitud de la suma
factorizada. En W16 hay ventanas de cuatro piernas
en adelante: la ausencia de subcúbicos de dos piernas
no excluye toda sustracción de umbrales.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_neutral_factorization_cuts.py`.
