# R2454 · Un nivel positivo para el generador

Revisión de [core-left §§3 y 6](https://github.com/Eianex/4d-strings/blob/6b6e46f5/agents/opus-5.5-high/reports/core-left.md). Resultado condicional, álgebra y control exacto. No se presupone supersimetría del espacio-tiempo.

## Qué exige el quark

En el marco perturbativo cerrado de corrientes superconformes unitarias, [Erler y Shiu, sección 2](https://arxiv.org/pdf/hep-th/0108230#page=3) resumen la obstrucción de Dixon, Kaplunovsky y Vafa, incluida la necesidad de un mismo lado para las cargas quirales. En unidades de carga central ordinaria hay 15 − 3D/2 disponibles en el interior. Para D ≥ 4 hay a lo sumo 9. Por tanto se puede usar esta cota antes de fijar D si se restringe la comparación a D ≥ 4.

Para SU(n) con nivel bosónico residual l, el coste es (n² − 1) × (1/2 + l/(n+l)). La parte que depende de l crece con él. Con l nulo los fermiones adjuntos en el sector antiperiódico no generan una representación fundamental. Al exigir l ≥ 1, color cuesta al menos 6 y débil 5/2. Una corriente abeliana y su compañero cuestan 3/2. Total 10. Tampoco se evita la obstrucción pasando solo la hipercarga al lado periódico de un fermión sin masa. Una carga abeliana no nula añade peso positivo al mínimo de Ramond, y el resto unitario no puede compensarlo.

La cuenta reproduce el límite de la literatura bajo esas hipótesis. No se ha derivado de nuevo el teorema general de corrientes. Elegir entre lados críticos bosónicos y supersimétricos convencionales es una restricción de partida. La desigualdad no demuestra que toda teoría imaginable conserve 24 bosones a la izquierda.

## Qué añade un nivel positivo

Suponemos cuatro planos transversales libres de la supercuerda derecha, un único giro que actúa en planos completos, dimensiones grandes pares entre 2 y 10 y ninguna proyección adicional que distinga espines en planos quietos. Tomamos como premisa la asimetría de cargas a igual mano y la exclusión por CPT de 2, 6 y 10 de [R8380](https://github.com/Eianex/4d-strings/blob/e5694747/agents/opus-5.5-high/reports/origin-review.md). La exigencia de asimetría se refiere al espectro completo a cargas fijas.

La hipótesis nueva es que en el sector del propio generador, de orden exactamente seis sobre los bosones derechos, exista al menos un estado de masa cero del sector antiperiódico con excitación de energía positiva, sin contribución de momento interno ni otros costes. No lo implica la mera presencia de un quark, que vive en otro sector. Usamos [las energías de los planos libres](../CONSTRUCCION.md).

1. Un solo plano girado en magnitud t, entre cero y media vuelta, deja un presupuesto (1 − t)/2. Si t es menor que media vuelta, solo pueden entrar cuantos bosónicos de coste t y un único fermión de coste 1/2 − t. Los modos de los planos quietos cuestan como mínimo 1/2. Con el fermión sobra t/2, insuficiente para otro cuanto e imposible de dejar sin gastar. Sin fermión, n cuantos obligan a t = 1/(2n+1), de orden impar. A media vuelta hay modos cero pero ningún coste positivo tan pequeño como 1/4. Queda excluido un solo plano girado para cualquier orden vectorial par. Esto elimina D = 8. [R2451](astra-chiral-phases.md) por sí solo no lo hacía.
2. Queda D = 4 con las premisas de CPT. Un segundo plano quieto emparejaría las manos por la inversión de los dos espines de R2451. En el sector de Ramond hay modos cero de los dos planos intactos en todas las potencias. Cambiar ambas ocupaciones conserva la paridad y todas las fases del grupo cíclico. Por tanto deben girar tres planos.
3. Sean a, b y c las magnitudes positivas en sextos, entre 1 y 3. El presupuesto en doceavos es 6 − a − b − c. A lo sumo vale 3. Todos los modos positivos cuestan un número par de doceavos. La única posibilidad es 2. La suma de los tres enteros vale 4, así que las magnitudes son 1, 1 y 2. El vacío vale −1/6. Coinciden los dos mínimos sin pedirlo. No hemos fijado los signos, la elevación de espín ni el espectro izquierdo.

El control (1,2,3) en sextos deja presupuesto nulo. Puede tener materia en el vacío, que excluimos expresamente. Si el nivel positivo se pide solo en una potencia, puede tener orden impar aunque el generador tenga orden par. Si se permite un momento interno, la diferencia de energía puede pagarse de otra manera. La implicación no explica el origen del orden seis ni selecciona una dinámica de expansión.

[Programa](../agents/astra/scripts/fermion_balance.py) y [pruebas](../tests/test_astra_fermion_balance.py). Se enumeran todas las magnitudes en sextos, incluidos giros de media vuelta. Se impone exclusión fermiónica por modo, sin contar degeneración de modos cero. Se estudia posibilidad energética antes de la proyección, condición necesaria para el estado físico solicitado.
