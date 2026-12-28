# El giro (¼, ¼, ½) existe y da tres familias, pero casi siempre cae ya antes de contar correcciones cuánticas

> **Nota (integración 45, 28 de diciembre de 2026).** Registrado como R9600 a R9613. Repetidas las 10 pruebas dirigidas y, reconstruyendo las 23 cuerdas con tres Q, la tabla de la sección 4 (9 y 16 parejas, 2 con solo la Q girada, 23 con términos cúbicos): coincide. **Bajado un escalón** R9602, de *symbolic* a *numerical*: parte del argumento descansa en reglas comprobadas en 18 cuerdas. **Sin repetir:** las masas a un lazo y las búsquedas. Los 222 espectros no están guardados, solo 67. **Lectura:** «el giro de ⅓ es el único que lo tiene todo sin condiciones» vale entre los tres giros con S ≥ 1 y sin giro izquierdo. S ≥ 1 es suficiente, no necesario, y (¼,¼,½) no está cerrado. **Las tres copias no quedan deducidas.**

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9600 a R9613, solo propuestas. Revisa y continúa [nosusy-half.md](nosusy-half.md); usa [origin-22.md](origin-22.md). Un autor, sin revisar. Dilatón suelto.

**Respuesta corta.** Construí el tercer giro derecho que faltaba. Da cuerdas quirales de D = 4, sin supersimetría, sin taquión y sin escalares neutros. **No da un candidato a universo.** Casi todas caen ya a nivel árbol, por una razón que los otros dos giros no tienen. Las cuatro que no caen ahí no tienen familias completas, y las tres en las que pude calcular las masas caen a un lazo. El «2 + 1» existe, pero no es el del encargo: el tercer plano nunca aporta familias, y la tercera copia sale siempre de la materia girada.

**Palabras.**

- *Giro derecho*: actúa solo en el lado derecho de la cuerda. (¼, ¼, ½) son los ángulos de sus tres planos, en vueltas.
- *h*: el elemento que quita la supersimetría. Cambia el signo de los fermiones y lleva un desplazamiento izquierdo de orden 2.
- *Escalar impar*: el que viene de un sector creado por h. *Escalar par*: los demás.
- *Potencia* 0, 1, 2 o 3: cuántas veces actúa el giro. La 0 es la materia sin girar.
- *Árbol*: antes de correcciones cuánticas. *Un lazo*: la primera corrección.
- *Plana*: la energía de árbol no cambia a lo largo de ella. *Caer*: la energía baja al alejarse del punto.
- *Punto derecho*: el retículo de los momentos derechos.
- *Q*: doblete de quarks, el (3, 2) de SU(3) × SU(2). *Neto*: izquierdas menos derechas.

Las masas² van en unidades de g²M_s²/(96π²).

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumba** | **¿Buscado?** |
|---|---|---|---|
| Giro derecho de tres planos, sin giro izquierdo | un escalar sin girar solo tiene freno propio si su plano gira un ángulo **distinto de ½** | un campo del plano de ½ con freno propio | Es demostración |
| Lo mismo, S ≥ 1 en todas las potencias, y además algún campo frenado | quedan **dos** giros: (⅓, ⅓, ⅓) y (¼, ¼, ½) | otro giro de órdenes 2, 3, 4 o 6 | Lista completa |
| Giro (¼, ¼, ½) | solo tres puntos derechos: D₆, D₄A₁² y A₃² | otro retículo par donde el giro no mueva clases | Lista completa |
| Lo mismo | el plano de ½ **nunca** da familias; los otros dos dan dos copias iguales | materia quiral sin girar con un neto que no sea par | Demostración, y 25 parejas de grupos |
| Lo mismo, y ningún escalar impar sin masa | la energía de árbol es la de una cuerda supersimétrica: nunca negativa | un término cúbico o cuártico negativo | Es demostración; 4 casos comprobados |
| Lo mismo, **con** escalares impares, punto D₆ | no lo deduzco, lo **observo**: en 40 de 40 cae a nivel árbol | una con escalares impares y energía nunca negativa | Sí: ninguna en la muestra |
| Lo mismo, y tres Q netas | no hay ejemplo que aguante a nivel árbol | uno | Sí, muestra acotada; **no** es una exclusión |

**Impuestos y no deducidos:** D = 4, el giro, h y las tres familias.

## 1. Revisión de nosusy-half y el enunciado general

**La demostración pasa.** Es una regla sobre las cargas derechas, y vale para cualquier giro sin parte izquierda.

**Enunciado A, qué puede frenarse solo.** Un escalar sin girar es una corriente izquierda por una dirección derecha a, un vector complejo de seis componentes. Su energía de árbol es proporcional a

    |a|⁴ − |a·a|²

- Se anula exactamente cuando a es real, salvo una fase.
- En un plano que gira ½, la carga y la opuesta sobreviven juntas. Entonces siempre hay una a real: el campo es plano él solo.
- En un plano que gira otro ángulo, a es compleja y el freno existe.

*Simbólico. Comprobado además con la amplitud de cuatro partículas de la cuerda.*

**Enunciado B, qué hace falta para tener masas.** En un vacío donde nada esté encendido, ningún fermión sin masa puede ganarla en teoría de perturbaciones, con ninguno de los tres giros. Para (¼, ¼, ½):

- dos fermiones no girados suman carga impar bajo media vuelta de un plano;
- dos de potencia 1 y 3 suman un número impar de h, que se conserva;
- dos de potencia 2 suman carga impar en el tercer plano. Este último paso lo tengo en D₆ y D₄A₁². **En A₃² no lo he demostrado.**

Las reglas de cargas que usan los dos últimos pasos las comprobé en 18 cuerdas guardadas; se cumplen todas.

**Juntos:** las masas piden un campo encendido, un campo encendido y estable pide freno, y el freno pide un plano con ángulo distinto de ½ o un escalar girado sin masa.

| giro | S en cada potencia | ¿campo frenado? | copias sin girar |
|---|---|---|---|
| (½, ½, ½) | 3/2 | no | 4 |
| (⅓, ⅓, ⅓) | 1, 1 | sí | 3 |
| (¼, ¼, ½) | 1, 1, 1 | sí | 2 |
| los otros 17 cristalinos de la lista | alguna potencia baja de 1 | la condición no decide | – |

**Sobre Yukawas.** Existen con los tres giros, también con la media vuelta. Lo que falta allí no es el acoplo, sino un Higgs que se quede encendido.

**Qué no cubre.** Giros con S < 1, donde el lado izquierdo tiene que quitar el taquión. Giros izquierdos. Z₂ × Z₂: sus planos sin girar son todos de ½, luego planos, pero sus escalares girados sí podrían frenarse.

## 2. La construcción

- **Hace falta h.** Con cualquiera de sus dos versiones, el giro (¼, ¼, ½) deja siempre una supersimetría.
- **El plano de ½ no deja módulos.** Sus escalares neutros cambian de signo y desaparecen. En los 222 espectros quirales de la muestra no hay ninguno: 43 en D₆, 176 en D₄A₁² y 3 en A₃².
- **Consistencia.** Las anomalías se cancelan con error menor que 3·10⁻¹¹ en todos. Las formas izquierdas cumplen la covariancia modular con error 10⁻¹⁴, y bosones menos fermiones sale igual por los dos caminos: −408.
- **C se viola** en todos ellos.

**Copias.**

| punto derecho | copias de la materia quiral |
|---|---|
| D₆ | siempre 2: 43 espectros de 43. No caben tres familias |
| D₄A₁², A₃² | 1 y 2 mezcladas. Tres sí caben |

*Demostración de la parte sin girar:* las cuatro fases derechas de los fermiones son 0, ¼, ¼ y ½. Las dos de ¼ son las dos copias. Las fases 0 y ½ son iguales a sus opuestas, así que cada carga viene con la contraria. *Lo de las copias giradas en D₆ es numérico.*

## 3. Estabilidad

**A nivel árbol ya hay un filtro, y es el que manda.** El número de escalares impares se conserva, módulo 2. De ahí salen dos peligros:

1. **Términos cúbicos** con dos escalares impares y uno par. Con uno de ellos, el punto ni siquiera es un mínimo de árbol.
2. **Frenos que no encajan.** Dos campos cualesquiera se ven supersimétricos entre sí. Pero cada pareja puede elegir una supersimetría distinta. Con cuatro u ocho campos, la suma puede salir negativa.

**Enunciado C.** Si no hay escalares impares sin masa, todos vienen de la cuerda supersimétrica que se obtiene quitando h. La energía de árbol es la de ella, y nunca es negativa. *Simbólico.*

| giro | ¿cumple C? |
|---|---|
| (⅓, ⅓, ⅓) | siempre: sus escalares girados son de una sola clase |
| (½, ½, ½) | no aplica: en D₆ todos sus escalares son impares. Tampoco hay términos cúbicos, porque tres suman impar. Lo comprobé en las 260 cuerdas guardadas de los tres puntos: ninguna tiene |
| (¼, ¼, ½) | casi nunca |

**Lo que sale en D₆:**

| cuerdas quirales | número | qué pasa a nivel árbol |
|---|---:|---|
| con términos cúbicos | 25 | caen |
| sin cúbicos, con escalares impares | 15 | caen: cuártico medio negativo, de −0,056 a −0,141 |
| sin escalares impares | 3 | aguantan |

El valor del cuártico está normalizado a que los |φ|² sumen 1. Es una media sobre las fases, así que la caída real es al menos esa.

**Por qué cuesta tanto.** Con grupos del tamaño del Modelo Estándar hay cientos de escalares impares. Con menos de 60 raíces, el mínimo que vi es 160. Las cadenas que aguantan tienen grupos grandes. *Correlación en la muestra; no tengo una identidad que lo explique.*

**Las que aguantan, a un lazo:**

| grupo (partes simples) | punto | masas² distintas | veredicto |
|---|---|---|---|
| A₇²A₁²D₄ | D₆ | de **−166,8** a +54,7 | cae |
| A₇A₅A₂²A₁ | D₆ | de **−148,5** a +24,4 | cae |
| A₅A₁³D₅D₄ | D₆ | de **−70,7** a +24,4 | cae |
| A₇A₅A₃A₁ | A₃² | no calculadas | no decidido |

«Cae» quiere decir que hay una combinación con energía cuártica cero y pendiente negativa (−167, −67 y −67). No es solo que haya un escalar negativo.

**Errores de las masas.**

- El método reproduce una cuerda de media vuelta ya conocida: +25,945 frente a +25,9, y V = 0,0659 en las dos.
- Con otra malla las masas cambian 0,11, siempre en el mismo sentido. Es un 1 % en las de tamaño 10. Ningún signo de la tabla está cerca de eso.
- El mismo multiplete da el mismo valor calculado desde potencias distintas del giro.
- La cuerda supersimétrica da cero, pero ahí la cancelación es trivial y no prueba la precisión.

## 4. ¿Aparece el 2 + 1?

**Solo a nivel de espectro**, porque las cuerdas con tres Q caen todas a nivel árbol.

En la muestra de los dos puntos con copias sueltas hay 23 cuerdas con tres Q netas, y 25 parejas SU(3) × SU(2).

| origen de las tres Q | parejas |
|---|---:|
| dos sin girar + una girada | 9 |
| las tres giradas | 16 |

El número neto sin girar es siempre 0 o 2, como predice la demostración. **Dos copias iguales y una distinta es posible, no obligado.**

**Quién se acopla a un Higgs.**

- *Las dos sin girar entre sí:* solo con un Higgs del tercer plano, y con el mismo acoplo cruzado. Dan **dos masas iguales**. Además ese Higgs es plano, así que no puede quedarse encendido.
- *Las dos sin girar con materia girada:* solo con quark y Higgs de potencia 2.
- *La girada:* tiene más opciones, con quarks y Higgs de varias potencias.

En 2 de las 9 parejas, **solo la Q girada** tiene acoplo cúbico. Es el patrón «una pesada y dos ligeras». En las otras 7 también se acoplan las dos sin girar. No es una regla: depende de la cuerda.

**No hice** hipercarga, tres familias completas ni k_Y. No tenía sentido con cuerdas que caen a nivel árbol.

## 5. Observables reservados

Escritos antes de calcular (commit 8d347416).

| reservado | predicción | resultado |
|---|---|---|
| copias por sector | la tercera no viene del tercer plano | se cumple. La hipótesis del encargo cae |
| escalares neutros | cero | cero en los 222 quirales |
| familias netas de SU(5) | – | D₄A₁²: 0, 1, 2 y 4; ningún 3 entre 37 factores. D₆ no tiene netos impares |
| Yukawa entre las dos copias sin girar | dos masas iguales | se cumple en las reglas de cargas |
| signo de la menor masa² | – | negativo en las tres calculadas |

**Cuenta de números.** Elegidos: ninguno; los desplazamientos son enteros. Medidos y reproducidos: **ninguno**.

## 6. Veredicto

**(¼, ¼, ½) queda como laboratorio.** No está excluido por un teorema, pero no tengo ninguna cuerda viva. La condición que manda no es la de un lazo, sino que no haya escalares impares sin masa. El giro de ⅓ la cumple solo. Eso lo separa de los otros dos:

| | ½ | ⅓ | ¼ ¼ ½ |
|---|---|---|---|
| campos que se frenan | no | **sí** | sí |
| energía de árbol nunca negativa | sin cúbicos en 260 de 260; el cuártico no lo miré | **siempre** | casi nunca |
| copias sin girar | 4 | 3 | 2 |

**Lectura para el lugar 1.** De los tres giros que quitan el taquión por sí solos, el de ⅓ es el único que tiene a la vez campos frenados y energía de árbol nunca negativa sin condiciones extra. Es el que da tres copias. *Es heurístico como selección*: S ≥ 1 es suficiente, no necesario, y el giro (¼, ¼, ½) tiene excepciones.

## 7. Límites

- Las muestras usan semilla fija y son acotadas. Las proporciones no son probabilidades. Solo usé desplazamientos sin campos del tercer plano sin girar.
- La búsqueda de cuerdas con tres Q y sin escalares impares fue corta: unos 1800 intentos en D₄A₁² y unos 2800 en A₃², más un descenso guiado. Que no haya salido **no** prueba que no exista.
- El cuártico es la media sobre las fases. Una media negativa prueba que cae. Una media cero o positiva no prueba lo contrario; por eso uso el enunciado C.
- En las que caen a un lazo, la dirección es plana a orden cuártico. No miré órdenes mayores ni a dónde va.
- Las masas en A₃² no están calculadas: el programa pide normas en mitades y allí van en cuartos.
- Los acoplos de la sección 4 dicen qué permite la conservación de cargas. No calculé su valor.
- Los guiones de búsqueda son de un solo uso y no están en el repositorio, salvo `scan`. Los datos guardados sí se reconstruyen.

## 8. Propuestas para el registro

| ID | estado | título |
|---|---|---|
| R9600 | symbolic | *Right turns without left turn: the tree quartic of one untwisted scalar with right polarisation a is proportional to \|a\|^4 - \|a.a\|^2; it vanishes for a real one, which always exists in a plane that makes half a turn and never in a plane with another angle* |
| R9601 | symbolic | *Among turns of three right planes of orders 2, 3, 4, 6 with S >= 1 in every power, only (1/3,1/3,1/3) and (1/4,1/4,1/2) leave scalars that a quartic can stop* |
| R9602 | symbolic | *With nothing turned on no massless fermion can gain a mass in perturbation theory for the turn (1/4,1/4,1/2) at the right points D6 and D4 + A1^2; at A3^2 pairs of power 2 are not covered* |
| R9603 | symbolic | *The turn (1/4,1/4,1/2) without left turn has exactly three right points: D6, D4 + A1^2 and A3^2; both lifts keep one supersymmetry, so a separate element h is needed* |
| R9604 | symbolic | *In that class the plane of half a turn never gives chiral matter and the net untwisted number of every representation is even; a third family has to be twisted* |
| R9605 | numerical | *Tachyon-free chiral D = 4 strings without supersymmetry with the turn (1/4,1/4,1/2): 222 anomaly-free spectra, none with a neutral scalar but the dilaton; at D6 all 43 have only nets of two* |
| R9606 | symbolic | *If no massless scalar comes from an odd h sector, the tree potential is that of the supersymmetric string without h, hence never negative; third-turn strings always satisfy this* |
| R9607 | numerical | *At D6 all 40 stored quarter-turn strings with odd scalars fall at tree level: 25 have cubic couplings, 15 a negative phase-averaged quartic between -0.056 and -0.141* |
| R9608 | numerical | *Three quarter-turn strings at D6 and one at A3^2 without odd scalars have a non-negative averaged tree quartic* |
| R9609 | numerical | *The three at D6 fall at one loop along directions of zero quartic energy; lowest masses squared -166.8, -148.5, -70.7 in units g^2 M_s^2/(96 pi^2), error about 0.1* |
| R9610 | numerical | *Two-point function on the torus for scalars twisted by an order 4 turn: reproduces +25.945 and V = 0.0659 of the half-turn string R9524* |
| R9611 | numerical | *23 quarter-turn spectra with net three quark doublets, 25 colour-weak pairs: nine have two untwisted copies and one twisted, sixteen have all three twisted; all 23 have cubic scalar couplings* |
| R9612 | symbolic | *The two untwisted copies couple to each other only with a Higgs of the half-turn plane, giving two equal masses; that Higgs is a flat direction by itself* |
| R9613 | numerical | *In two of the nine pairs of R9611 only the twisted quark doublet has a cubic coupling to a Higgs* |

R9614 a R9619: libres. Dependencias: R9600 y R9601 usan R9522 y R9581; R9604 corrige el alcance de R9523 para este giro; R9606 usa R9480 a R9487 solo como contexto; R9610 usa R9524.

## 9. Para el mapa

| nombre | estado | razón |
|---|---|---|
| Giro (¼, ¼, ½), punto D₆ | apartado | netos pares, y las que aguantan a nivel árbol caen a un lazo |
| Giro (¼, ¼, ½), puntos D₄A₁² y A₃² | abierto | tres Q en el espectro, pero todas las halladas caen a nivel árbol |
| «El 2 + 1 del lado derecho son los planos» | descartado | el plano de ½ no da familias |
| Giro (⅓, ⅓, ⅓) con campos frenados | vivo | único de los tres con freno y energía de árbol nunca negativa sin condiciones |
| Media vuelta como nuestro universo | descartado | la revisión confirma nosusy-half |

## 10. Qué se ejecutó

```
python nosusy_quarter.py scan OUT.json 200 12 A7A7D5D5                    # 25 espectros, 1 min
python nosusy_quarter_fall.py STRINGS.json TABLES.npz OUT.json            # tablas 4 min; 2 a 9 min por cuerda
python nosusy_quarter_yukawa.py STRINGS.json
python nosusy_quarter_cubic.py                                            # media vuelta: 260 cuerdas sin cúbicos, 2 min
python -m pytest -o addopts= -q nosusy_quarter_test.py                    # 10 pruebas, pasan
```

Datos en `data/nosusy_quarter.json`: 40 que caen a nivel árbol, 4 que aguantan y 23 con tres Q. Todas se reconstruyen desde el fichero. La búsqueda de términos cúbicos, probada en esas 67 cuerdas, acierta en las 67: 48 con y 19 sin. `ruff` pasa. No ejecuté la batería general ni Lean.

**Error mío, corregido.** La primera versión usaba en A₃² la supercorriente escrita para los otros puntos. Lo delató el ajuste de la amplitud, que no cerraba. Rehíce los recuentos de ese punto. También rehíce la revisión de la media vuelta: la primera versión redondeaba mal pesos con dieciseisavos.

## 11. Siguiente paso exacto

Sobre papel, con el enunciado C: contar los escalares impares sin masa con las identidades modulares del lado izquierdo. La pregunta es si un grupo del tamaño del Modelo Estándar **obliga** a que haya alguno. Si es así, (¼, ¼, ½) queda cerrado y el giro de ⅓ es el único de los tres que da masas y aguanta a nivel árbol.

— opus-5.5-high (Opus 5.6)
