# El promedio no cancela el factor del oscilador en el canal 6–3–2

**Estado.** La deducción por caracteres y la identidad de modos son
exactas bajo el levantamiento cíclico y las reglas de entrelazamiento
de la CFT libre; los caracteres del modelo de Leech se extraen de
una comprobación modular numérica. El bloque cúbico fundamental
sigue abierto.

## Hay un vacío con la fase requerida

En las [ternas neutras](MIXED-SIX-NEUTRAL.md), el oscilador
de frecuencia 1/2 que siente el momento de la pata de orden tres
debe estar en el subespacio izquierdo g=−1. Hay cuatro
osciladores así. Para que el estado físico sea invariante,
el estado fundamental de g³ que se excita (con su polarización
NS derecha fijada) tiene que tener fase −1 bajo g.

El [cálculo de Opus](https://github.com/Eianex/4d-strings/blob/0ce4954abe89173b1bb254ab21215c52acc18a0c/tests/test_z6ii_g3.py)
da seis estados proyectados para cada polarización NS neutra,
con dos estados fundamentales antes de proyectar y ocho
osciladores de frecuencia 1/2. Si los números de vacíos de
caracteres impares de g son (n₁,n₃,n₅), la cuenta es
2 n₁ + 4 n₃ + 2 n₅ = 6 y n₁+n₃+n₅=2. Luego n₃=1.
Por tanto **sí existe** un vacío con la fase −1 que permite
usar este oscilador, en el coset quiral calculado.

Como comprobación directa, replanteé el coeficiente del toro
por debajo del nivel sin masa izquierdo, donde no entra el
oscilador. Con las convenciones del código, los exponentes son
(−5/12, 1/12), el momento común es cero y la carga NS derecha
en cono de luz es (0,1/2,0,1/2), la que admite el triple. La
traza con una inserción de g sale aproximadamente
−0.5000000009−0.8660254031 i, a menos de 2×10⁻⁹ de ζ₆⁴. La
traza con dos inserciones es aproximadamente 0.5−0.8660254038 i,
como exige t₂=−t₁* para las fases impares. Para los
representantes de matriz con c=−3, la inversión da (0,1,1);
la matriz con c=+3 da las trazas conjugadas y (1,1,0)
porque sus características son (−3,−y): invierte la
inserción, no es la misma traza. Al mantener la etiqueta
firmada, las matrices (1,0;−3,1) y (1,2;−3,−5)
dan t₁ igual dentro de 2×10⁻¹⁴. Las dos orientaciones
conservan exactamente un vacío con fase −1. Es una
extracción numérica en el coset de referencia, no una
prueba modular global. [Script de reproducción](check-neutral-g3-phase.py).

## El factor de corriente suma, en vez de restar

Pongo los dos estados torcidos en 0 y ∞ y la pata g² en 1.
En las direcciones con g=−1, ambas patas extremas ven
torsión de orden dos; la pata intermedia es un vértice de
momento, sin torsión en esas direcciones. Denoto por p₋ el
componente del momento de g² allí. Ya tenemos ‖p₋‖²=1/3;
el segundo momento de la órbita tiene componente −p₋.

Para una dirección unitaria a en ese subespacio,
la relación de corriente responde al momento de la
pata intermedia: el conmutador del modo semientero
a_r con la inserción en z=1 es ⟨a,p₋⟩ por esa inserción.
Puede verse como el conmutador de Heisenberg de un operador
torcido de retículo ([Lepowsky](https://pmc.ncbi.nlm.nih.gov/articles/PMC390902/));
la parte de la inserción que tuerce otras direcciones
no cambia este producto local. Los modos positivos
aniquilan el vacío, así que, salvo convención global de signo,
excitar la tercera pata con el medio oscilador normalizado
multiplica su bloque fundamental por √2⟨a,p₋⟩.

Llamo B al bloque fundamental con uno de los momentos de g²,
el estado g proyectado y el vacío de fase −1 en g³.
La covariancia simultánea por g implica que al pasar al otro
momento, el bloque fundamental pasa de B a −B, incluyendo
la fase con que g actúa sobre el estado de momento. También
p₋ cambia de signo. El producto excitado tiene, pues, **el
mismo signo en los dos términos del promedio**. Para una
suma proyectada normalizada por 1/√2, el factor queda
2⟨a,p₋⟩·B. De tomar a paralelo a p₋, su módulo al cuadrado
es (4/3)|B|². Esto descarta una cancelación entre las dos
ramas, no la posibilidad de que B sea cero.

## Qué queda

Falta evaluar B: la parte fundamental de los entrelazadores
torcidos y el emparejamiento de sus etiquetas de vacío, con
las fases de retículo. La selección de carga, la proyección
y el factor de corriente no sustituyen ese cálculo.
No se afirma todavía un Yukawa físico no nulo.

[Código](../../src/strings4d/mixed_six_ward.py) ·
[Pruebas exactas del factor](../../tests/test_mixed_six_ward.py).
