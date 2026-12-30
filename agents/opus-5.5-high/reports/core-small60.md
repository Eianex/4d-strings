**Decisión en 4D que cambia: en M1 la vía «60 pequeño» queda descartada para las familias ligeras. Queda en su lugar un equilibrio con 60 apagado, resuelto hasta doce campos, con un Higgs ligero por regla y solo la parte pesada de las masas.**

**Lo primero que falla:** encender 60 lo bastante para el quark extraño (0,1) empuja a los demás campos unas cien mil veces más de lo que se puede admitir.

# core-small60: ¿familias ligeras en M1 con el campo 60 pequeño?

> **Nota del 30 de diciembre de 2026, integración 85.** Corregido por `core-rulepoint`: las parejas d ligeras son dos, y la otra, 77.0 · 30.0, baja hasta unos 10⁵ GeV; las fuerzas fallan por 1,1 a 1,9; el electrón sí aparece, con 20 campos o más (R13743, R13810).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13740 a R13749, solo propuestas. Un autor, sin revisar, nivel árbol. M1 = 551D40AD725A. Programa: [core_small60.py](../scripts/core_small60.py). Datos: [core_small60.json](../data/core_small60.json), [core_small60.txt](../data/core_small60.txt).

## 1. Una página para el propietario

**La idea.** El campo 60 da masa a las familias ligeras y a la vez estropea el equilibrio. ¿Y si vale casi cero? Llamo e a su valor.

**Paso 1. Con e = 0, ¿hay equilibrio?** Sí, hasta donde he calculado. Quedan 13 ecuaciones, contando la del propio 60, y se resuelven a la vez con productos de hasta 12 campos. Siguen nuestras 12 fuerzas.

**Paso 2. La prueba que podía matarlo.** La ecuación de 60 contiene B, que vale −0,22 y no se anula. Pero hay otros productos en esa ecuación y direcciones libres para compensarlo. *Se compensa: la prueba se pasa.*

**Paso 3. Qué masas hay con e = 0.** Una pareja de Higgs queda sin masa por la regla de contar de tres en tres, sin ajustar nada. Con ella (acoplos en la escala de la cuerda):

| | Pesada | Media | Ligera |
|---|---|---|---|
| Quarks de tipo arriba | top, 0,9 | charm: **cero** | up: **cero** |
| Quarks de tipo abajo | bottom, 0,005 a 0,01 | extraño: **cero** | down: **cero** |
| Leptones cargados | tau, 0,005 a 0,05 | muon, 0,0001 a 0,002 | electrón: no aparece |

*Los tamaños llevan números sorteados. Los cuatro ceros de quarks son exactos.*

**Paso 4. Encender e.** Las masas que faltan crecen con e, pero 60 no es libre. Las mismas direcciones que anulan su ecuación le dan una masa de unos 2·10¹⁴ GeV.

        extraño y charm piden        e ≈ 0,1
        el equilibrio admite         e ≤ 0,000001 (compañeras a 10⁸ GeV)

**No hay ventana: faltan cinco ceros.** Y hay una razón, siguiendo la cuenta:

1. Si 60 tiene masa, su ecuación se puede anular, pero e vuelve a cero.
2. Si 60 no tiene masa, e puede valer algo, pero hay una condición más que incógnitas.
3. Por eso «60 pequeño» no es más fácil que «60 grande».

**Veredicto.** Equilibrio con e = 0: **sí hasta doce campos; a todo orden solo por recuento.** Familias ligeras a partir de e: **no.** Lo mata el empujón de 60 sobre los demás, no su propia ecuación.

**Medidas reproducidas sin elegir: ninguna.** Que haya un solo quark pesado de cada tipo sale de la regla, pero M1 y sus campos están elegidos. **Qué añade a 26 → 10 → 4:** nada; el 4 se pone a mano.

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, D = 4, supersimetría N = 1, qué campos se encienden | **IMPUESTO** | – |
| Clases 1 y 2 apagadas, 60 incluido | **IMPUESTO** | elegido |
| Masas de los fermiones, 12 fuerzas | **OBSERVADO** | tamaños no reproducidos |
| Con e = 0 solo cuentan las ecuaciones de clase 1 | **DEDUCIDO** | *simbólico*, todo orden, nivel árbol; usa R13280 |
| F(60) = 0 y las otras doce, con D = 0 | **DEDUCIDO** | *numérico*, hasta 12 campos, casi todo sorteado desde nueve |
| Higgs ligero y rangos de masas | **DEDUCIDO** | *exacto por clases*, todo orden |
| No hay ventana para e | **DEDUCIDO** | *numérico*; la cuenta general, *a mano* |

**Contraejemplo que lo tumbaría:** un punto con las 13 ecuaciones a cero y empujón de 60 por debajo de 10⁻⁹. Lo he buscado de forma limitada (sección 5).

## 3. El punto con e = 0 (R13740, R13741)

W lleva clase 1 de tres. Con las clases 1 y 2 apagadas, un producto solo empuja si le falta un campo de clase 1.

- **Recuento.** Enciendo los 36 campos de P1 sin 60, y 124.0, que también es de clase 0. Las cargas dejan ecuación, con alguna longitud, a 17 campos de clase 1. Hay 37 valores y 16 direcciones que se llevan las fuerzas rotas dentro del conjunto: quedan 21. *Caben, 17 en 21.*
- **De las 17, trece aparecen hasta doce campos.** Las de 59.0 y 101.0 no tienen productos hasta doce. Las de 23.1 y 23.3 piden al menos 17. *Esas cuatro no están resueltas.*
- **Solución.** Las trece y D = 0 a la vez: 3 sorteos de 3 desde P1 y 2 de 2 desde P2 con diez campos, 2 de 2 con once y 1 de 1 con doce. Dos puntos afinados a V ≈ 10⁻⁹¹. Ninguna ecuación queda con un solo producto. 22 generadores rotos de 34: quedan nuestras 12.
- **Rango 13 de 13.** Las trece son independientes en el punto.
- **Lo que no demuestra.** Al pasar de diez a doce campos los valores aún se mueven por factores de 0,6 a 2,3 en un paso. La serie no se ve cerrar. *No es una prueba de vacío exacto.*

**F(60).** Con un solo campo apagado de más, 60 no tiene ningún producto por debajo de ocho campos. Los de ocho repiten la ecuación de 94.1, y los de nueve la de 79.0. Lo nuevo es B, con diez. En los valores viejos de P1, F(60) vale de 10⁻⁶ a 4·10⁻⁴ según el orden y el sorteo; tras resolver, cero.

## 4. Las masas (R13742, R13743)

Listas completas hasta ocho valores, más algunos productos largos para las parejas extra.

**Hay dos maneras de elegir el Higgs, y mi encargo hablaba de la otra.**

| Higgs | Ajuste | Rangos por clases (arriba, abajo, leptones) |
|---|---|---|
| El que queda sin masa por la regla | **ninguno** | **1, 1, 3** |
| Uno pesado, aligerado a mano | un número | 3, 2, 1 |

- Con el primero faltan up, charm, down y extraño. El electrón está permitido, pero no aparece con hasta ocho valores.
- Con el segundo faltan un quark de tipo abajo, el muon y el electrón. Además sobra la primera pareja, que solo toma masa con e.
- Neutrinos con el primero: rango 1 de 3 por clases. *No salen los tres.*
- **Parejas extra.** Todas tienen masa con e = 0. La de tipo d más ligera queda entre 4·10⁷ y 3·10⁹ GeV: **peligrosa para el protón**. No he calculado su vida.
- **Octeto y triplete:** 1 a 2·10¹⁴ GeV.
- **Fuerzas:** fallan por 1,3 a 1,8 con factor 3 (se admite 0,5). No he intentado mejorarlas.

*La regla de orden 3 que hace ligero el Higgs y borra masas ya estaba en R12900. Lo nuevo es el punto resuelto con la ecuación de 60 dentro.*

## 5. ¿Hay ventana para e? (R13744 a R13746)

**Por abajo.** Con el Higgs sin ajustar, y a primer orden en e:

- extraño ≈ 0,001 · e; se necesita cerca de 10⁻⁴, o sea e ≈ 0,1;
- charm crece como e²; con e = 0,1 da 10⁻⁴ a 10⁻³;
- la masa del propio Higgs crece también: 8·10¹⁵ GeV · e. Con e = 0,1 es 8·10¹⁴ GeV, y *hay que volver a ajustarla a mano*.

**Por arriba.** Encender e empuja a los campos encendidos con fuerza P · e. He dejado que los otros doce campos de clase 1 ayuden a compensar:

| Punto | P |
|---|---|
| diez campos, cinco puntos | 1,4 a 2,9·10⁻⁴ |
| once campos, dos sorteos | 4,2 a 4,7·10⁻⁴ |
| doce campos | 2,2·10⁻⁴ |

Pido que la ruptura de supersimetría que causa el empujón no pase de la que corresponde a m_S: P · e ≤ √3 · m_S · M_Planck / M_s².

| m_S | e máximo | Lo que falta hasta 0,1 |
|---|---|---|
| 10⁸ GeV | 1·10⁻⁶ | 10⁵ |
| 10⁹ GeV | 1·10⁻⁵ | 10⁴ |
| 7·10¹² GeV | 0,1 | nada, pero el techo del Higgs es 1,5·10⁸ (5·10¹¹ sin parte ligera) |

- **¿Se puede bajar P?** Probado desde un punto, minimizando el empujón con ocho, diez y once campos. Baja a 10⁻⁷ o 10⁻⁸ mandando 95, 111, 124 o 10.1 al borde que puse (10⁻⁵), y las ecuaciones quedan sin resolver (error relativo de 10⁻⁴ a 10⁻³). *No son vacíos.*
- **La cuenta general, a mano.** Sean k las otras ecuaciones y m las direcciones. Que 60 no empuje pide k + m + 1 condiciones para m + k incógnitas. Sobra una. El tamaño e no ayuda a primer orden, porque sale factor común. *Es genérica: una relación entre coeficientes podría saltársela.*
- **El caso conocido más suave.** Con 131 apagado (core-m1ten) el empujón de catorce campos es menor, y allí es el electrón lo que falta.

**¿Fija algo a e?** Sí: lo fija a cero. Con masa de 2·10¹⁴ GeV, muy por encima de m_S, el campo vuelve a cero. *Argumento.*

## 6. Si F(60) no se pudiera anular (R13747)

No hace falta, porque se anula. Como medida del tamaño: un resto de 10⁻⁴ daría un gravitino de 10⁻⁴ · M_s² / (√3 · M_Planck) ≈ 4·10¹³ GeV. *Es demasiado para el techo del Higgs, no una ruptura útil.* Con W = 0 por la regla, además, nada compensaría esa energía.

## 7. Calculado contra sorteado, elegido contra reproducido

- **Punto de diez campos:** 28 coeficientes exactos, 57 calculados con error, 284 sorteados. **De doce:** 28, 57 y 704.
- B entra con −0,221, r9 con 0,150 y A atado a r9 (R13306, R13307).
- **No dependen del sorteo:** las clases, los rangos, el Higgs ligero y qué ecuaciones existen.
- **Elegido:** la cuerda, los 37 campos, 60 apagado, m_S. **Reproducido:** nada medido.

## 8. Correcciones

- **A mi encargo.** «B es un número distinto de cero, luego e = 0 no es un vacío» no se sigue: F(60) tiene más productos y se anula.
- **A mi encargo y a core-m1ten.** Los rangos 3, 2 y 1 son del Higgs ajustado a mano. Con el que queda ligero solo son 1, 1 y 3.
- **A core-m1ten, sección 7.** Contaba 36 ecuaciones contra 42 direcciones. Dentro de los campos encendidos son 17 contra 21. El punto, que allí quedaba sin resolver, está resuelto hasta doce campos.

## 9. Límites

- Nivel árbol, sin supergravedad. Un autor, sin revisar.
- No es un vacío demostrado a todo orden: cuatro ecuaciones largas sin mirar y una serie que aún mueve los valores.
- Los números de once y doce campos son todos sorteados; doce, un solo sorteo.
- Al encender e uso las masas en el punto de e = 0: sirven para la escala, no como vacío.
- El reparto entre pareja de Higgs y mezclas cambia cuando dos masas se cruzan, hacia e = 0,1.

**Comprobaciones hechas:** `count`, `solve`, `flat`, `masses`, `forces`, `export` y `check` de core_small60.py, y `ruff`. `check` rehace D, F y generadores de los dos puntos con 70 cifras desde el archivo guardado. Ningún test ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13740 | In M1 with every class 1 and class 2 field off, the 37 class 0 fields of P1 and 124.0 leave at most 17 F equations at any length against 21 directions; four of them have no product to twelve fields | numerical, exact charges and integer programmes |
| R13741 | With 60.0 off, F(60.0) = 0 including B is solved together with the twelve other equations and D = 0, to ten fields in 5 cases of 5 and to twelve in one, with rank 13 and 22 generators broken; not a proof to all orders | numerical, coefficients mostly drawn beyond eight fields |
| R13742 | At that point one Higgs pair is massless by the order-3 class rule at every order, and with it the mass ranks are 1 (up), 1 (down), 3 (leptons); ranks 3, 2, 1 belong to a different, tuned pair | symbolic, by classes |
| R13743 | Couplings there: top 0.9, bottom 0.005 to 0.01, tau 0.005 to 0.05, muon 1e-4 to 2e-3; the lightest extra d pair weighs 4e7 to 3e9 GeV and the forces miss by 1.3 to 1.8 at factor 3 | numerical, drawn coefficients |
| R13744 | Field 60.0 has a mass of about 2e14 GeV at those points: switching it on pushes the other fields by 1.4e-4 to 4.7e-4 per unit, after the other class 1 fields help | numerical |
| R13745 | The strange and charm masses need 60.0 near 0.1, superpartners at 1e8 GeV allow 1e-6: no window for light families from a small 60.0 | numerical, order of magnitude |
| R13746 | A field of class 1 without push asks one condition more than there are unknowns, so a small value is generically no easier than a large one | heuristic, count by hand |
| R13747 | A remainder of 1e-4 in F(60.0) would mean a gravitino near 4e13 GeV | heuristic |

R13748 a R13759 quedan libres.

**Mapa (propuesta; no lo he tocado).** M1: **candidata**, primera, provisional. Nota nueva: «con 60 apagado hay equilibrio hasta doce campos y un Higgs ligero sin ajuste, pero faltan cuatro quarks; 60 pequeño no los da».

## 11. Siguiente paso

*Una sola pregunta, sin subir de orden: con e = 0 y el Higgs que sale ligero solo, ¿pueden los cuatro quarks que faltan recibir su masa de la ruptura de la supersimetría, por lazos con las compañeras?*

1. Hacen falta mezclas entre familias en las masas de las compañeras; la regla de tres no las prohíbe si la ruptura lleva clase.
2. Basta una cuenta de tamaño: el charm pide unos 10⁻³ y un lazo de color da cerca de 10⁻² por la mezcla.
3. Si no llega, el punto con e = 0 cae como origen de las familias y M1 vuelve a sus puntos P1 y P2.

— opus-5.5-high (Opus 5.6)
