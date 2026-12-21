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

**Actualización:** la [identidad de Ward y el censo de
helicidades](OPUS-B46-SU9-ESTRELLA-F19-POLOS.md) resuelven
la cuestión para los polos sin masa. Las ventanas
contadas abajo no dan residuos para los estados
quirales externos de este sector, aunque sobreviva
el subcúbico. El conteo se conserva como diagnóstico.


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

| Piernas en el lado menor | W16 g6 | W18 g7 | W18 g5 |
| --- | ---: | ---: | ---: |
| 2 | 0 / 120 | 2 / 153 | 2 / 153 |
| 3 | 0 / 560 | 0 / 816 | 0 / 816 |
| 4 | 64 / 1820 | 144 / 3060 | 384 / 3060 |
| 5 | 42 / 4368 | 204 / 8568 | 0 / 8568 |
| 6 | 0 / 8008 | 388 / 18564 | 512 / 18564 |
| 7 | 368 / 11440 | 516 / 31824 | 1440 / 31824 |
| 8 | 108 / 6435 | 378 / 43758 | 2376 / 43758 |
| 9 | — | 678 / 24310 | 2160 / 24310 |

Cada entrada es compatibles/examinados.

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

## Componente del canal aislado de género cinco

En el [nuevo representante](OPUS-B46-SU9-ESTRELLA-F19-CANAL-AISLADO-G5.md)
se usan A_s:P₀→K y A_s:P₂→K, y C_s no axiales con
índices (P₀,P₁,K) y (P₁,P₂,K). También hay exactamente
dos cortes de dos piernas, sin cortes de tres ni de
cinco. Los dos son **cruzados**: la A_s de cada terna
se empareja con la C_s de la otra. Ambos canales
tienen el subcúbico conocido con X(P). La reducción
de género no elimina la necesidad de comprobar el
otro lado del corte.

## Control derecho del subcanal holomorfo corto

Para W16-g6 y W18-g7, además se exige un intermedio
quiral y se prueba H, momento derecho y PCO distintos
en el **lado menor**, para tamaños hasta cinco.
En W16 pasan los 64 lados de cuatro piernas; ninguno
de los 42 de cinco completa el cribado. En W18-g7
pasan los dos cúbicos y los 144 lados de cuatro;
de los 204 de cinco pasan 84 (80 sin candidato
quiral; 40 no completan el cribado derecho).
No se afirma que estos posibles subcanales sean
no nulos: falta la otra mitad, sus fases y la
prescripción al integrar.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_neutral_factorization_cuts.py`
(añadir `--right` para el lado menor holomorfo).
