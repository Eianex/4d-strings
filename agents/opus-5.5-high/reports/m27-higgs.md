Decisión 4D que cambia: **M27 no pasa a ser la cuerda de trabajo sin supersimetría.** Su Higgs la lleva a romper la carga eléctrica y después a una inestabilidad de árbol, sin parar antes.

# M27-HIGGS: el Higgs de M27 cae sin mínimo hasta un taquión

> **Nota (integración 50, 29 de diciembre de 2026).** Registrado como R10000 a R10009. M27 queda **apartada**. El siguiente paso de la sección 12 ya no apunta a M26 ni M28: la línea sigue por M14 ([top-recheck.md](top-recheck.md)).

> **Nota (integración 51, 29 de diciembre de 2026).** **Corregido (R10102, [nosusy-flipped.md](nosusy-flipped.md)):** «de tres a nueve pares 10 + 10bar» sumaba partículas y antipartículas, y lo mismo «entre 10 y 27 pares 5 + 5bar». La vía volteada está mirada y no funciona en ninguna de las ocho.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R10000 a R10009 (propuestos). Un solo autor. M27 es la cuerda (14, 76, 94) con torsión 1 de [nosusy-sixth.md](nosusy-sixth.md).

## 1. Resultado

1. **La dirección del Higgs es exactamente plana a nivel árbol**, y la cuerda deformada se conoce de forma exacta. Por eso la energía a un lazo se calcula a lo largo de todo el camino, no solo su pendiente.
2. **No hay ningún mínimo por el camino.** La energía baja siempre hasta un punto donde un escalar masivo pasa a tener masa² negativa ya a nivel árbol (un taquión). Ahí el cálculo deja de valer.
3. **La carga eléctrica no sobrevive.** Hay ocho componentes de dobletes con la misma masa. La combinación que más baja no es la neutra: rompe el electromagnetismo. La diferencia sale de los términos siguientes al cuadrático.
4. **El color tampoco está a salvo.** Las 21 componentes con color siguen con m² negativa sobre el camino neutro, y 3 de ellas también sobre el camino que de verdad gana.
5. El Yukawa del único up **sí** existe: cumple todas las reglas. El fallo de M26 no se repite aquí.

| | |
|---|---|
| **Impuesto (elegido)** | Cuatro dimensiones, el giro derecho (1/6, 1/6, 1/3), el signo h, y M27 dentro de una lista. Un lazo. Se enciende solo la familia de los ocho dobletes degenerados |
| **Deducido** | Planitud exacta; energía a un lazo en toda la familia; ausencia de mínimo; el camino más bajo rompe la carga; punto y cargas del taquión; masas de árbol de los fermiones sobre el camino neutro |
| **Contraejemplo que lo tumbaría** | Un mínimo de la energía antes del taquión, o una combinación neutra más baja que la que rompe la carga. Buscado con 3 arranques libres en los 4 parámetros, a tres tamaños: no aparece |

**Palabras.** *Nivel árbol*: sin partículas virtuales. *Un lazo*: la primera corrección cuántica. *Plano*: que no cuesta energía a nivel árbol. *Taquión*: escalar de masa² negativa a nivel árbol. M_s es la escala de la cuerda (M_s² = 1/α′) y g su acoplo. Las m² a un lazo van en unidades de g²M_s²/(96π²).

## 2. Paso 0: ¿existe de verdad el acoplo del up?

Sí. En este punto todo campo derecho es una exponencial pura, también en los planos girados. Un acoplo de dos fermiones y un escalar no necesita cambio de imagen, así que basta con que la suma de momentos sea cero en el retículo completo, izquierdo y derecho.

- Up: potencias 1 y 2, y Higgs de potencia 3. Defecto de momento derecho 0 en los tres colores.
- Control propio de la regla: la función de partición deformada da esas mismas masas sin mirar acoplos (sección 5).
- **Frenos cuárticos.** «F = 0» dice ahora algo más fuerte: la corriente derecha del campo conmuta con la del Higgs. Lo comprobé en los 21 con color y en los 2 de carga 1 de la sección 5: el conmutador es cero con error menor que 10⁻⁹. Esos escalares no tienen freno a ningún orden, no solo al cuártico. *Numérico.*

## 3. La dirección, exacta

Las dos componentes del par tienen cargas izquierdas opuestas, w y −w, y **el mismo estado derecho**. El par es entonces el producto de una corriente izquierda y una derecha. Ese tipo de producto se puede encender a cualquier tamaño sin coste.

- La corriente derecha A es suma de 16 raíces de un álgebra D₄. Cumple [A, A*] = 0 (error 4·10⁻¹³). Por eso hay dos corrientes derechas que conmutan, no una.
- M27 es un cociente de orden 2 de una cuerda mayor, con más simetría. Solo **uno** de los cuatro términos de su función de partición nota el Higgs. El resto se cancela en la diferencia de energías.
- El tamaño del Higgs es un ángulo hiperbólico x. En el camino neutro, M_W = M_s senh x exactamente.

**¿A qué otra cuerda lleva?** El camino es un radio que crece: para x grande se abriría una quinta dimensión. No se llega, porque el taquión aparece antes.

**Prueba del método.** La curvatura de la energía en el origen tiene que dar la masa del Higgs obtenida en nosusy-sixth con otro cálculo. Sale −105,28, frente a −105,296. No hay ningún parámetro ajustado. Los recuentos de estados salen enteros con error 3·10⁻⁶.

## 4. La energía a lo largo del camino

Los ocho dobletes degenerados forman una matriz real de 4 × 2. Salvo simetrías de gauge, lo que queda son 4 números: la energía es función de una matriz 2 × 2. Dos casos extremos:

- **Neutro**: conserva color y carga eléctrica.
- **De rango uno**: conserva el color, pero ninguna copia de la carga eléctrica. Es la misma configuración con otra orientación relativa de los dos pares.

ΔV es la energía menos la del origen, en M_s⁴, para la fase derecha de 30°. La energía del origen es +0,028.

| x | ΔV, neutro | ΔV, rango uno |
|---:|---:|---:|
| 0,05 | −0,000550 | −0,000553 |
| 0,10 | −0,002160 | −0,002191 |
| 0,15 | −0,004744 | −0,004893 |
| 0,20 | −0,008211 | −0,008679 |
| 0,25 | −0,012484 | −0,013722 |
| al llegar al taquión | −0,0353 | −0,0154 |
| x del taquión | **0,436** (0,549 con la fase 0°) | **0,265** (0,332) |

- La minimización libre sobre los 4 números, a x = 0,10, 0,20 y 0,25, termina siempre en el rango uno con fase 30°.
- **El camino neutro es una cresta.** A igual tamaño, girar hacia el rango uno siempre baja.
- El camino neutro llega más lejos y más abajo antes de su taquión, pero no es estable hacia los lados.

**El taquión.** Es un escalar con h impar, de masa² (2/3) M_s² en el origen, que se aligera con el Higgs encendido. En el camino de rango uno no tiene color, es un 8 de SU(8) y tenía carga ±1/2. En el camino neutro hay además tripletes de carga 1/6. **Ninguno es eléctricamente neutro.** No sé dónde termina la caída después de él.

**Tamaño.** En el camino neutro el final está a M_W ≈ 0,45 a 0,58 M_s. En el de rango uno, los bosones débiles más pesados llegan a √2 senh x ≈ 0,38 a 0,48 M_s. El punto no depende de g: no hay parámetro en la clase que lo acerque a la escala débil, salvo el dilatón, que no está fijado y no cambia el cociente. **La jerarquía queda abierta.**

## 5. Los demás campos con el Higgs neutro encendido

**A nivel árbol, exacto.** Un fermión con carga 1 bajo w pesa exactamente M_W; con carga 0 o 1/2 sigue sin masa, a cualquier tamaño del Higgs.

| tipo | hay | pesan M_W | sin masa |
|---|---:|---:|---:|
| up (2/3) | 3 | 1 | 2 |
| down (1/3) | 6 | 4 | 2 |
| leptón cargado | 10 | 2 | 8 |

Esto confirma con otra vía el «un solo up» de R9848. Añade una relación: el up pesado, cuatro down y dos leptones pesan **lo mismo que el W** a la escala de la cuerda. En la naturaleza m_t/m_W ≈ 2,1 a baja energía. No la cuento como reproducida: falta la evolución con la escala, y los down iguales al up van en contra.

**A un lazo.** m² de los escalares con color o carga que seguían sin masa de árbol:

| escalar (componentes) | origen | x = 0,2 | x = 0,43 | en el camino de rango uno |
|---|---:|---:|---:|---|
| color, carga 1/3 (6) | −45,3 | −45,4 | **−55,8** | ganan masa de árbol |
| color, carga 1/3 (3) | −30,5 | −25,5 | −18,1 | ganan masa de árbol |
| color, carga 1/3 (3) | −30,0 | −26,3 | −18,7 | **−25,3** en x = 0,25: sigue negativa |
| color, carga 2/3 (3) | −26,2 | −21,2 | −13,8 | ganan masa de árbol |
| color, carga 2/3 (6) | −15,1 | −15,2 | **−25,6** | ganan masa de árbol |
| sin color, carga 1 (1) | −90,2 | −74,7 | −48,3 | **−64,1** en x = 0,25: sigue negativa |
| sin color, carga 1 (1) | −20,0 | −16,2 | −8,7 | gana masa de árbol |

De las dos fases derechas (0° y 30°) pongo la de 30°; la otra difiere en menos de 0,8.

- Ninguna cambia de signo antes del taquión. Doce componentes con color acaban más negativas que en el origen.
- **Sin calcular:** 24 componentes de carga 1/2 sin color (m² −11,0 y −11,9). Siguen sin masa de árbol a cualquier tamaño, pero para ellas este método no sirve.
- Las dos que faltan hasta 28 son los compañeros cargados de los dobletes: son la propia caída hacia el rango uno.

**No aplica (paso 3).** Sin mínimo no hay espectro en el mínimo, ni escala de SU(8), ni masas de los otros quarks que dar.

## 6. ¿Otra cuerda de la lista corregida lo evita?

- Las tres familias completas solo están en tres cuerdas; Higgs en dos: M27 y (216, 242, 133). La segunda no permite masas de quarks (ya sabido). **No hay relevo directo.**
- Los ocho SU(5) tienen entre 10 y 27 pares 5 + 5̄ escalares y entre 3 y 9 pares 10 + 10bar, y **ningún adjunto**. Romper SU(5) al Modelo Estándar pediría el camino «volteado», con un 10 encendido e hipercarga mezclada con un U(1). No comprobado: es lo único abierto aquí.
- Las 165 ternas sin representante siguen sin mirar. No las persigo: no hay candidata.

**Criterio reutilizable.** Si el Higgs es un par (w; K), (−w; K) con el mismo estado derecho, su energía exacta sale en unos minutos con estos guiones. Conviene pasarlo antes que nada a cualquier candidata sin supersimetría. Si además el doblete lleva otro SU(2) oculto, aparece la misma familia con un punto que rompe la carga, y hay que comparar los dos.

## 7. Cuentas

- **Elegido:** M27 en su lista; la familia de campos encendidos. Ningún número continuo.
- **Reproducido:** ninguna masa medida.
- **Reservados** (commit 811391d0):

| | resultado |
|---|---|
| H1, el Yukawa del up no se anula | se cumple |
| H2, dirección exactamente plana | se cumple |
| H3, sin mínimo antes de un taquión o de x ~ 1 | se cumple: taquión en 0,26 a 0,55 |
| H4, algún escalar con color sigue negativo | se cumple |
| H5, ningún parámetro baja la escala del W | se cumple dentro de esta familia; no es una prueba general |
| curvatura = −105,296 | se cumple |
| combinación ganadora | la que rompe la carga; no lo había previsto |

## 8. Correcciones

- nosusy-sixth decía que el par «siempre se puede girar a la dirección eléctricamente neutra». Es cierto para un par (w, −w). **No** lo es para la combinación de pares que más baja, que allí quedaba empatada.
- Dos errores míos en las curvas de masa de la sección 5, corregidos antes de concluir. Primero usé una sola de las tres partes de la corriente derecha. Después, en los campos de potencia impar, sumé solo la mitad de los sectores que hacían falta. Lo delató comparar la misma función en dos bases: diferían en un 26 a 84 % y ahora coinciden con error menor que 10⁻⁶ en los siete tipos. Los borradores anteriores del código (hasta 55405852) no sirven para estas masas. La energía y el taquión no dependían de esto.

## 9. Límites

- Un lazo. Dilatón suelto y energía del vacío sin cancelar.
- Solo la familia de los ocho dobletes. Mezclarla con otros campos podría bajar más; no la salvaría.
- Cerca del taquión, un lazo puede mover algo el punto donde aparece.
- La energía tiene control independiente (la curvatura). Las masas de la sección 5 se controlan con dos bases, con el término infrarrojo (menor que 0,06; debe ser cero) y con el ajuste de la cola (error menor que 0,07), todo con el mismo código.
- Que el camino de rango uno rompa la carga es para la hipercarga encontrada, que era la única de la búsqueda. No he buscado otra carga eléctrica dentro del grupo que queda.
- Lo que pasa después del taquión es una pregunta abierta.

## 10. Registro propuesto

| ID | estado | título |
|---|---|---|
| R10000 | numerical | *In M27 the tree Yukawa of the single up quark conserves the full left and right lattice momentum* |
| R10001 | symbolic | *A pair of scalars (w; K), (-w; K) with the same right state and [A, A\*] = 0 is an exactly flat deformation: a left current times a commuting right current* |
| R10002 | numerical | *The Higgs pair of M27 is of this kind: right D4, commuting plane A2; M27 is an order-2 quotient of a string with more symmetry and only one sector depends on the Higgs* |
| R10003 | numerical | *The curvature of the exact one-loop energy of M27 reproduces the Higgs mass -105.296 of the two-point function* |
| R10004 | numerical | *The one-loop energy of M27 falls without a minimum along the neutral Higgs direction up to a tree tachyon at M_W = 0.45 to 0.58 M_s* |
| R10005 | numerical | *Among the eight degenerate doublet components the lowest combination breaks electric charge; free minimisation at three sizes ends there; tree tachyon at x = 0.265 to 0.332* |
| R10006 | numerical | *The first tree tachyons on the Higgs family of M27 are odd scalars, fundamentals of SU(8), none electrically neutral* |
| R10007 | numerical | *With the neutral Higgs pair on, one up, four down-type quarks and two charged leptons of M27 have tree mass exactly M_W; the others stay massless* |
| R10008 | numerical | *The 21 coloured scalar components of M27 without tree mass keep negative one-loop mass squared up to the tachyon; three also on the charge-breaking path* |
| R10009 | numerical | *The eight SU(5) strings of the corrected list have no massless adjoint scalar and three to nine pairs 10 + 10bar* |

R10010 a R10019: libres. Todos dependen de R9845 y R9846, menos R10001. R9847 necesita la corrección de la sección 8.

## 11. Mapa

- M27: **apartado**. Cae por su propio Higgs, rompe la carga eléctrica y llega a un taquión de árbol sin mínimo antes.
- (216, 242, 133) torsión 0: **apartado**, sin cambios.
- Ocho SU(5) de la lista corregida: **abierto**. Sin adjunto; solo queda la vía volteada.

## 12. Siguiente paso

El lugar de viabilidad conjunta debe seguir con las candidatas con supersimetría (M26 o M28). Si se vuelve a esta clase, una sola comprobación corta: en los ocho SU(5), si el 10 + 10bar escalar forma un par con el mismo estado derecho y si su energía baja antes que la del Higgs.

## 13. Órdenes

Desde `agents/opus-5.5-high/scripts`, con `PYTHONPATH=../../../src:.`:

```
python m27_higgs_energy.py energy.json                       # 6 min
python m27_higgs_masses.py energy.json.pkl masses.json       # 45 min
python m27_higgs_extra.py minimum energy.json.pkl            # 2 min
python m27_higgs_extra.py tachyon
python m27_higgs_extra.py su5 even.json c_even.json          # ficheros de nosusy-sixth
python -m pytest -o addopts= m27_higgs_test.py               # 5 pruebas
```

Datos: `data/m27_higgs.json`. Las 5 pruebas pasan, y ruff también. No se han lanzado la batería completa ni Lean.

---

# Anexo: declaración previa (commit 811391d0)

`opus-5.5-high` (Opus 5.6). IDs R10000 a R10019. Ya visto, por tanto no reservado: todo nosusy-sixth.md (m² = -105,296 del par de dobletes, 21 y 28 componentes sin masa de árbol, un solo up).

### Idea previa, sin cálculo
Si las dos componentes del par tienen cargas izquierdas opuestas (w, -w) y el mismo estado derecho K, el par es el producto de una corriente izquierda por una derecha. Entonces la deformación sería exacta, y la cuerda deformada, un orbifold de orden 2 de una red con un solo parámetro t. Solo un término de la función de partición dependería de t.

### Observables reservados
1. ¿Obedecen el Yukawa del up y los cuárticos F = 0 todas las reglas (carga izquierda, momento derecho completo, planos)? Control: un acoplo no nulo conocido.
2. ¿K1 = K2 en el par? ¿Es plana de forma exacta la dirección?
3. Curvatura de V(t) en t = 0 a partir de la función de partición: tiene que dar -105,296. Es la prueba del método, con otro programa.
4. Forma de V(t): mínimo a distancia finita, caída sin fin o taquión a un t crítico.
5. Signo de las m² a un lazo de los escalares con color y con carga que siguen sin masa de árbol, sobre la dirección.
6. Cuántas de las combinaciones degeneradas conservan la carga eléctrica en el punto más bajo.

### Hipótesis que se pueden tumbar
- H1. El Yukawa del up no se anula. Falsador: suma de momentos distinta de cero en un plano.
- H2. La dirección es exactamente plana a nivel árbol. Falsador: K1 distinto de K2 sin corriente derecha común.
- H3. V(t) no tiene mínimo antes de que aparezca un taquión de árbol o de t de orden 1. Falsador: un mínimo con t menor que 1.
- H4. Algún escalar con color sigue con m² negativa sobre la dirección. Falsador: todos suben.
- H5. No hay parámetro de la clase que baje la escala de la masa del W respecto a M_s. Falsador: uno.
