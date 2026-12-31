**Qué se construye:** parejas de partículas ligeras porque su fuerza se rompe tarde. El tamaño de los valores pequeños sale de la masa m de las compañeras. No hay un mando continuo para ellos.
**Qué cambia:** (29, 90, 254, 0, 445) queda cerrada en este modelo: *ningún conjunto de campos grandes con D = 0 junta sus fuerzas a menos de 0,5.* El método queda listo para cuerdas nuevas.
**Nuevo y comprobación, elegido:** nuevos, el programa completo y su prueba en cuatro cuerdas. Conocido, que un valor puede salir de competir con m. **Elegido:** los valores grandes valen 1 en unidades de la cuerda, y qué conjunto de campos se enciende.

# 1. Una página para leer

**Paso 1. La idea.** Una cuerda trae unas 60 parejas de más. Unas deben pesar mucho y otras poco. Con un solo tamaño de valores no salía. Aquí hay dos tamaños:

- grandes, que respetan una carga
- pequeños, que la rompen

Una pareja que choca con esa carga espera a los valores pequeños. *Es ligera porque su fuerza se rompe tarde.*

**Paso 2. El tamaño pequeño no se elige.** Sale de igualar el empuje del freno con un término de n campos. Con n = 4 es 2,8 · 10⁻⁴. Con b valores pequeños, la pareja pesa m si b = n − 2.

**Paso 3. Qué piden las fuerzas en esta cuerda.** Contado en parejas que pesan m:

| Parejas | Hay | Ligeras que hacen falta |
|---|---|---|
| tripletes de carga 1/6 | 8 | 4,6 al menos |
| dobletes sin hipercarga | 5 | 4,4 al menos |
| carga 1/2 | 44 | 1,3 como mucho |

**Paso 4. La búsqueda.** Cada campo neutro es grande o no lo es. Son 59 tipos. El programa recorre el árbol entero. Corta una rama solo cuando una cota demuestra que ya no puede servir. Exige que los campos grandes cancelen las fuerzas entre ellos, D = 0. Incluye fuerzas y reglas de cualquier orden, también las de orden tres.

**Paso 5. El resultado.** *Ningún conjunto baja de 0,5.* El árbol se cerró entero. Lo mejor que encontré:

| Tamaños | Fallo |
|---|---|
| cada clase de parejas con el peso que más convenga entre M y m | 1,1 |
| los que salen de verdad del freno | 3,9 |

**Paso 6. Qué lo bloquea.** Las 44 parejas de carga 1/2 y los cinco dobletes sin hipercarga. Los campos que dan masa a las primeras se la dan también a los segundos. En el mejor caso quedan ligeros 5 tripletes y 4 dobletes, y se cuelan 5 parejas de carga 1/2. *Cada una de esas cinco estorba 0,6.*

**Paso 7. El método funciona donde la cuerda ayuda.** Lo probé en (69, 31, 24, 2, 3), que ya murió por el protón. Allí el fallo baja de 3,8 a 0,76, con los tamaños que salen solos. No llega a 0,5. Y es un caso escogido: 78 de los 798 conjuntos que miré bajan de 1. *No lo cuento como acierto.*

**Decisión.** No sigo con cuerdas de este tipo. La idea de dos tamaños se queda como herramienta.

# 2. A mano: tamaños que no se eligen

Letras: M = 5 · 10¹⁷ GeV es la cuerda. m = 4 · 10¹⁰ GeV son las compañeras. x es un valor dividido por M.

**Paso 1. El tamaño pequeño.** Un campo φ siente dos cosas:

- la masa del freno, que da una energía −m² φ² si su signo es negativo
- un término de n campos, φⁿ ÷ Mⁿ⁻³, que da la energía φ²ⁿ⁻² ÷ M²ⁿ⁻⁶

Se igualan cuando φⁿ⁻² = m Mⁿ⁻³. En unidades de M:

- x = (m ÷ M)^(1/(n − 2)), con m ÷ M = 8 · 10⁻⁸

| n | x | φ en GeV |
|---|---|---|
| 4 | 2,8 · 10⁻⁴ | 1,4 · 10¹⁴ |
| 5 | 4,3 · 10⁻³ | 2,2 · 10¹⁵ |
| 6 | 1,7 · 10⁻² | 8,4 · 10¹⁵ |

La fórmula del encargo es correcta. (`symbolic`, salvo factores de orden uno)

**Paso 2. Sus tres condiciones.**

- *Empuje.* La masa al cuadrado debe ser negativa. También vale positiva si el término cruzado A φⁿ es grande: A² mayor que 4 (n − 1) m². *El freno no nos dice cuál de las dos cosas pasa.*
- *Dirección plana.* φ debe ser una combinación que no cueste energía a su fuerza. En la práctica, un campo de cada signo, o varios cuyas cargas sumen cero.
- *El término de n campos debe existir*, y ninguno más corto en esa dirección.

**Paso 3. La masa que da.** Una pareja que recibe masa con b valores pequeños y los demás grandes pesa M · x^b. Con b = n − 2 sale *exactamente m*, para cualquier n. (`symbolic`) Es una igualdad útil: las parejas pesan como las compañeras sin que nadie lo ajuste.

| n | b = 1 | b = 2 | b = 3 | b = 4 |
|---|---|---|---|---|
| 4 | 1,4 · 10¹⁴ | m | menos que m | menos que m |
| 5 | 2,2 · 10¹⁵ | 9 · 10¹² | m | menos que m |
| 6 | 8,4 · 10¹⁵ | 1,4 · 10¹⁴ | 2,4 · 10¹² | m |

Por debajo de m, las compañeras rotas pueden dar otras masas. Tomo m como suelo.

**Paso 4. El tamaño grande.** Esta cuerda no tiene anomalía. Nada fija entonces los valores grandes. *Son una elección:* pongo x = 1, que es lo más favorable, y lo digo.

**Paso 5. El programa.** Busco una carga q. Los valores grandes son los neutros con q = 0. Hace falta:

1. que esos neutros cancelen las fuerzas entre ellos (D = 0),
2. que den masa a las parejas de carga 1/2,
3. que no se la den a los tripletes,
4. que permitan las masas de las familias.

En lugar de probar cargas al azar, ramifico: cada pareja de carga 1/2 elige con cuál se junta, y cada elección impone una ecuación a q. *Se corta en cuanto se juntan demasiados tripletes.* Así la búsqueda es completa.

**Paso 6. Cuenta honrada.** Con una pareja de carga 1/2 ligera la hipercarga sube 0,6 en 1/α. El margen es 0,5. Solo caben unas pocas. Diré cuántas reglas miré y qué parte acertaría por azar.

**Paso 7. Qué quedaría de una regla de orden tres.** Si la rompe un campo de carga 3 de una fuerza sin anomalía, la regla es exacta. Dejaría dos cosas: la partícula más ligera de clase 1 o 2, estable, y cuerdas cósmicas con una vuelta de un tercio a su alrededor. No deja paredes, porque es parte de una fuerza. (`heuristic`)

# 3. El cálculo

Programas: [build_twosizes.py](../scripts/build_twosizes.py) y [build_twosizes.cpp](../scripts/build_twosizes.cpp). Salida: [build_twosizes.txt](../data/build_twosizes.txt). Todo `numerical`, un lazo, freno `heuristic`, salvo donde se dice.

**Cuándo pesa una pareja.** Los campos grandes generan una red de cargas. La pareja pesa M si su carga total está en esa red. Con D = 0 y todos encendidos, los signos no estorban: el opuesto de cada carga también se puede formar. (`symbolic`)

**El momento derecho**, aviso de build-count74. Mi programa no cuenta campos grandes: solo pregunta si hay masa a algún orden. Miré los productos sin carga izquierda de las dos cuerdas. Llevan giro entero, sector 0 y momento derecho entero de norma par. *A todos los órdenes, las cargas izquierdas bastan.* La regla sí cambia los recuentos con pocos campos: **los números de build-lepton son mínimos y pueden quedarse cortos.**

**La cota.** El fallo se acota por debajo con unas 200 direcciones fijas. Cada pareja protegida pesa entre M · x (con n = 6 como mucho, un cuarto del camino) y m. La escala m va de 10⁶ a 3 · 10¹² GeV en pasos de 0,05 en el logaritmo.

| Cuerda | Conjuntos por debajo de 0,5 | Árbol | Mejor hallado, pesos libres | Mejor hallado, tamaños del freno |
|---|---|---|---|---|
| (29,90,254,0,445) | **ninguno** | completo, 1,2 millones de nodos | 1,1 | 3,9 |
| M72 | **ninguno** | completo, 1,3 millones de nodos | 1,6 | 3,9 |
| (69,31,24,2,3) | sí, muchos | parcial | 0,0 | 0,76 |
| M71 | sí, uno | 3 % | 0,0 | ninguno hallado; sin decidir |

- *El «ninguno» está demostrado por el programa. Los «mejores» no son mínimos demostrados:* esas búsquedas se cortaron al 3–11 %.
- En M72 el «ninguno» dice poco. Con el freno central, sus parejas no bajan de casi 0,5 ni eligiendo todos los pesos a mano.
- En (29,90,254,0,445) hay un conjunto con 3,7 que solo deja una regla de orden dos. *No vale:* todos los neutros la respetan y nada daría masa a las parejas protegidas.
- Si el freno se equivoca en un factor 5, el 3,9 pasa a 3,5 o 4,1.

**Los campos pequeños.** El tamaño con n solo vale si hay una dirección plana entre los neutros que los grandes dejan sin masa. En la mayoría de los conjuntos no la hay, o su término es de tres campos. Entonces la carga se rompe cerca de m, y lo protegido pesa m como mucho.

**El valor grande.** Las 44 parejas gastan más de 60 campos. Para que no estorben, los grandes deben valer 0,7 o más. *Es el borde de lo que se puede calcular.*

**La regla de orden tres.** Entra en el programa como una red con índice tres. No ayuda a ninguna de las dos cuerdas cerradas. Su resto sería una partícula estable y cuerdas cósmicas con un tercio de vuelta. (`heuristic`)

**¿Se combina con la fuerza de leptones?** En esta cuerda, no con éxito. Conservarla es pedir que los campos grandes tengan carga leptónica 0. Es un caso particular de lo que recorrí, y nada pasa. En general sí es compatible: la fuerza de leptones es una de las cargas que los grandes pueden guardar. Pero no protege tripletes, y haría falta una segunda fuerza.

# 4. ¿Sirve para las cuerdas con SU(8)?

*No tal como está. El motor de búsqueda sí; la entrada no.* No lo he probado en ninguna.

- **(8,5,4).** Hacen falta tres cambios: leer el giro (1,2,3)/6, repetir allí la prueba del momento derecho, y admitir solo campos pares, para no perder la paridad. El método puede elegir qué parejas esperan. No cambia lo que pesan los cuatro ochos si lo fija la fuerza oculta. *Y esos ochos son lo que hoy falla.*
- **(10,21,37).** Sirve para los neutros con SU(8) entera, después de escribir su lectura y añadir la clase de orden dos. No sirve para la rotura de SU(8) a Sp(4): el programa solo cancela fuerzas que conmutan. *Aquí es donde más puede dar:* la carga con anomalía ya fija el tamaño grande, que en mis cuerdas era elegido. Además falta materia de color ligera, justo lo que una carga puede guardar.

# 5. Límites

- Freno en su valor central para los «ninguno». Con un factor 5 de error no los he repetido.
- Valores grandes iguales a 1. Términos pequeños de hasta seis campos.
- No miré F = 0, ni los signos, ni las masas de las familias, ni el protón. No hizo falta: no pasó ninguna.
- El mejor caso supone que lo protegido llega a pesar m.
- En las cuerdas con anomalía exijo que se pague. En las dos cerradas no hay.
- Paré un proceso mío buscándolo por su ruta exacta entre los de su nombre. Era mío, pero la regla pide guardar el número. No toqué otros.
- Sin lector. `ruff` pasa. Sin pytest, Lean ni CI.

# 6. Títulos propuestos para el registro

| ID | Título | Estado |
|---|---|---|
| R18081 | A small value held by the superpartner mass m against a term of n fields has x = (m/M)^(1/(n−2)); a pair that needs n − 2 such values weighs m for every n | symbolic |
| R18082 | String (29,90,254,0,445): no set of large neutral values with D = 0, keeping any U(1) or finite rule, brings the three forces within 0.5 of the central brake, with protected pairs anywhere between a quarter of the way and m (complete search) | numerical |
| R18083 | The same for M72, whose content cannot reach much below 0.5 even with free masses | numerical |
| R18084 | In both strings the left charges alone decide which products are allowed at some order: products without left charge carry whole H momentum and an even right momentum | numerical |
| R18085 | Place (69,31,24,2,3): with large values at 1 and small ones fixed by the brake the forces miss by 0.76 instead of 3.8 with one size; 78 of 798 sets are under 1 | numerical |

R18086 a R18089 y R18120 a R18129 quedan sin usar.

# 7. Siguiente paso exacto

Escribir la lectura de (10,21,37) para este programa, con SU(8) entera y el tamaño grande que fija su anomalía. Preguntar una cosa: ¿hay una carga que guarde ligera materia de color sin tocar los tripletes que rompen el protón?

# 8. Mapa

- (29,90,254,0,445): **apartada**, las fuerzas no se juntan ni con dos tamaños.
- M72: **apartada**, lo mismo.
- M71: **en reserva**, sin decidir.
- (69,31,24,2,3): descartada antes por el protón; aquí, prueba del método.
