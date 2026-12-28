# M15 llega a la ventana del protón y las fuerzas en ceros completos de una W cortada; la serie aún no está bajo control

> **Nota (integración 37, 28 de diciembre de 2026).** **Corrección: los puntos B y D caen.** Con los coeficientes calculados y sin moverlos el residuo es 0,66 en B y 0,44 en D. Los ceros vecinos tienen la serie descontrolada (ρ = 1,41 y 1,73); en B se pierde el protón y en D las fuerzas (R8940, [m15-degree78.md](m15-degree78.md)). R8703 y R8706 quedan sustituidos. No se buscó más que el cero vecino.

> **Nota (integración 34, 28 de diciembre de 2026).** (1) **Higgs (R8711).** Las ecuaciones escritas de memoria se han comparado con las de [high-scale.md](high-scale.md), ya contrastadas con arXiv:1307.3536. Los términos escritos son correctos. Faltan los débiles a dos lazos, que suben λ unas 0,003. Por eso tan β en B pasa de 1,6 a 1,7 (entre 1,5 y 1,8 con errores y mezcla de stops), y en D es 1,55. **Es falso que a 10¹⁰ GeV no haya solución:** el límite de arriba es 5·10¹¹ GeV (R8740). El conflicto con la Yukawa del b sigue igual. (2) **Grado 6.** En A–F y S todo coeficiente desde grado 5 es sorteado: ni los valores antiguos ni los corregidos de `degree6-audit` entran. Ponerlos movería B y D; **no se han vuelto a resolver**. Es la tarea de `m15-exact`. (3) Los dos últimos grados pesan entre el 45 y el 68 %; el mensaje del tablero decía 42. (4) R8700 y R8707 se registran como *numerical*: son cuentas finitas de un programa. (5) La cuenta del protón en los cinco puntos de relations-4 no está guardada en el repositorio.

> **Nota (integración 35, 28 de diciembre de 2026).** **Corrección.** Los «ceros completos» de aquí lo son de una W cortada y con coeficientes sorteados desde grado 5. (1) [m15-exact.md](m15-exact.md) demuestra con la lista completa que ninguna W de M15 cortada a grado 9 o menos tiene un cero controlado (R8801): el punto B depende del corte. (2) En los puntos guardados el crecimiento de la serie, ρ, va de 0,84 a 1,75, así que no se apaga. (3) B y D **siguen sin resolverse** con los coeficientes calculados. R8804 habla de otros puntos A a E, los de `relations-4`. (4) Ya hay un cero con la serie ordenada (R8805), pero fuera de la ventana: las fuerzas fallan por unas 4 unidades (R8809).

Tarea `m15-window`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8700 a R8713, sin revisar. Continúa [d-couplings.md](d-couplings.md), [relations-4.md](relations-4.md) y [m16.md](m16.md). M15 = 3D9BBDB6B447.

**Son ceros para coeficientes genéricos, no vacíos de la cuerda.** W se corta a grado 8, 9 o 10. Los coeficientes cúbicos y de cuarto grado son exactos; los demás, sorteados.

# Resultado

**Lo que falla.**

* **La serie no está bajo control en los puntos que cumplen la ventana.** Los dos últimos grados aportan alrededor de la mitad del tamaño de cada ecuación. Al añadir un grado, el fallo de las fuerzas sube a entre 1,1 y 2,5 y hay que volver a mover el punto. A grado 10, el último grado aporta él solo un 31 %: no se ve que los términos se apaguen.
* **En la zona donde la serie se ordena mejor, la ventana no se alcanza.** El mejor punto falla las fuerzas por 1,27. Eso es una búsqueda fallida, no una imposibilidad.
* **Ningún punto cumple todas las pruebas.** Fallan las familias ligeras, los neutrinos y la masa del Higgs.

**Lo que sale.**

* **Existen ceros completos con protón y fuerzas a la vez, a grado 9 (punto B) y a grado 10 (punto D).** Lo que sigue es B. Las 28 ecuaciones F y todas las D se anulan (V = 5·10⁻¹³⁹). Las fuerzas fallan por 0,30 en 1/α. Los tres canales del protón por parejas d quedan justo en el límite, y la pareja Q extra queda muy lejos de él.
* **Pide compañeras pesadas: 8·10⁷ GeV en B.** Con m_S = 10 TeV el mismo punto falla por 4,0.
* **El intercambio de parejas d y las fuerzas ya no se excluyen entre sí en M15.** Se alcanzó menos de 0,5 en dos de los tres sorteos a grado 8; el tercero quedó en 0,79 y seguía bajando.

| pregunta | respuesta | estado |
|---|---|---|
| ¿Qué vevs faltaban? | los nueve que no estaban entre los 42 | *symbolic*, enteros |
| ¿Hay ceros con la ventana dentro? | sí, con W cortada a grado 8, 9 o 10 | *numerical*, V < 10⁻¹³⁰, coeficientes sorteados |
| ¿Persisten con más grados? | la ventana sí, a 8, 9 y 10, moviendo el punto cada vez; el punto no se queda quieto | *numerical*, un sorteo |
| ¿Hay ceros con la ventana y la serie controlada? | no encontrados | búsqueda fallida |
| ¿Hay una razón por cargas que lo impida? | hay un obstáculo parcial, no una prohibición | *symbolic* hasta grado 9 |

## 1. Qué vevs hacen falta

M15 tiene 51 campos neutros que pueden tener vev. Los puntos guardados encendían 42. Los nueve nuevos son v12, v13, v56, v80, v86, v90, v99, v105 y v114.

**Qué pareja despierta cada uno.** T107 es la pareja d que estropeaba al protón por ser demasiado ligera.

* T107 recibe masa de v90·v111 y de v56·v99.
* La pareja L46 y el triplete débil W necesitan v12 o v13.
* La pareja d71 usa v12·v37·v41·v74.

**Todas las ecuaciones.** Con los 51 vevs, las 28 ecuaciones F aparecen a grado 7 o menos. Tres son consecuencia de las otras por la simetría gauge oculta. Quedan 25 independientes contra 35 incógnitas complejas: **10 direcciones complejas libres**. El rango numérico lo confirma en todos los ceros juzgados: 66 condiciones reales independientes de 102 variables, y de las 36 restantes 16 son transformaciones gauge.

**Hay que llegar al menos a grado 8.** A grado 7 dos ecuaciones (56.0 y 56.2) tienen un solo término, y un solo término no se puede anular. (*Symbolic.*)

## 2. Qué piden las fuerzas

Escribo D, E, L y W para la suma de ln(M_s/masa) de cada tipo de pareja pesada. Una pareja en la escala de la cuerda cuenta 0. A un lazo, y con la pareja Q extra a m_S, las tres fuerzas se juntan si y solo si (tabla con 1/α = 10 en la escala de la cuerda)

    D = d₀ + L + 2W        E = e₀ + W

| m_S | d₀ | e₀ |
|---|---:|---:|
| 3 TeV | 45,3 | 41,1 |
| 10 TeV | 43,9 | 37,1 |
| 10⁶ GeV | 38,6 | 21,7 |
| 10⁸ GeV | 33,2 | 6,4 |
| 10⁹ GeV | 30,5 | −1,3 |

Subir m_S ayuda dos veces. El protón pide D pequeño, porque D grande significa parejas d ligeras. Y las parejas e de M15 suman poco: una sola, 4–75, tiene su primer término con 9 vevs. (*Symbolic*, un lazo.) Concuerda con `m16`: las compañeras a la escala del TeV son aquí la elección mala.

**m_S se elige, y el Higgs la limita.** Hice subir el acoplo cuártico del Modelo Estándar desde sus masas medidas. Las compañeras lo fijan en (g²+g′²)·cos²2β/8.

* A 10 TeV y por debajo no llega, o llega muy justo.
* A 10⁶ GeV pide tan β cerca de 2,4. A 10⁸, cerca de 1,6.
* Hacia 10¹⁰ GeV ya sale negativo y no hay solución.

Así que m_S entre 10⁵ y 10⁹ GeV es compatible con un Higgs de 125 GeV, pero **con tan β pequeña**. (*Numerical*, dos lazos solo en los términos principales, sin umbrales; escrito de memoria, sin referencia abierta.) Queda sin explicar por qué el Higgs es ligero: con m_S = 8·10⁷ GeV hay que ajustar su masa en una parte en unas 10¹¹.

## 3. Los puntos

Condiciones impuestas durante la búsqueda, no después: protón por encima del límite en los tres canales, Yukawa del top de al menos 0,4 y todas las parejas de W por encima de 3·m_S. m_S se deja libre entre 10⁴ y 10⁹ GeV.

| punto | sorteo, grado | fallo | m_S (GeV) | protón por parejas d | protón por la Q extra (años) | top; b; τ | último grado + anterior |
|---|---|---:|---:|---|---:|---|---:|
| A | 3, 8 | 0,27 | 2·10⁶ | pasa (1 veces el límite) | 5·10²⁸ (**falla**) | 0,4; 1,4; 0,14 | 47 % |
| B | 3, 9 | 0,30 | 8·10⁷ | pasa (1 veces el límite) | 7·10³⁷ | 0,4; 1,6; 0,3 | 50 % |
| C | 3, 9 | 0,53 | 4·10⁷ | pasa (1 veces el límite) | 2·10⁴¹ | 0,4; 0,17; 0,03 | 48 % |
| D | 3, 10 | 0,30 | 3·10⁸ | pasa (1 veces el límite) | 6·10³⁶ | 1; 2,2; 1,5 | 45 % |
| E | 2, 8 | 0,79 | 2·10⁸ | pasa (1,8 veces el límite) | 7·10³⁵ | 2,1; 2,2; 0,49 | 52 % |
| F | 1, 8 | 0,36 | 3·10⁶ | pasa (1 veces el límite) | 3·10²⁸ (**falla**) | 4,6; 6,3; 2,7 | 68 % |
| S | 1, todos | 1,27 | 2·10⁸ | pasa (1,1 veces el límite) | 7·10³⁹ | 0,035; 0,51; 2,2 | no aplicable |

* «Fallo» es el mayor error en 1/α de las tres fuerzas. Pido menos de 0,5.
* La pareja Q extra es la exigencia que descarta A y F: con m_S en unos 2·10⁶ GeV da vidas por debajo del límite. No estaba impuesta en la búsqueda.
* El neutrino más pesado va de 3·10⁻⁶ eV (C) a 6·10⁴ eV (D) y 3·10⁹ eV (F). No está predicho.
* En S, W no está cortada: lleva los términos dominantes de cualquier grado (hasta 44) de cada ecuación y de cada masa.

**Los cinco puntos completos de `relations-4`** (allí A a E; no son los de esta tabla). Medí su protón con los tamaños exactos de los cúbicos y cuárticos, y los coeficientes altos de esta tarea. **p → νK⁺ falla en los cinco, entre 10² y 10¹⁴ veces, en los tres sorteos.** Las fuerzas fallan por 1,8 o más con cualquier m_S de la lista. Sus coeficientes altos son otros, así que en ellos F no se anula con mi W: es una estimación de tamaños. Uno de ellos, resuelto de nuevo, fue la salida de las búsquedas de A a F: su punto C.

## 4. El punto B, prueba a prueba

| exigencia | valor en B | ¿cumple? |
|---|---|---|
| F = D = 0, 28 ecuaciones | V = 5·10⁻¹³⁹ a grado 9 | sí |
| tres fuerzas | fallo 0,30, con 1/α = 10,1 | sí, a un lazo |
| p → νK⁺ y p → e⁺π⁰ por parejas d | 1,0; 1,4 y 1,0 veces el límite | sí, sin margen |
| p → νK⁺ por la pareja Q extra | 7·10³⁷ años | sí |
| parejas pesadas de W | la más ligera, d71, a 7·10⁹ GeV | sí, por encima de m_S |
| Yukawa del top | 0,40 | sí, impuesta |
| Yukawas de los d | 1,6; 0,5; 0,13 | **no** |
| Yukawas de los leptones | 0,3; 0,1; 0,04 | **no** |
| segunda y primera familia u | 0,044 y 0,0002 | no: unas 40 y 100 veces grandes |
| Higgs de 125 GeV con m_S = 8·10⁷ | pide tan β ≈ 1,6; una Yukawa del b de 1,6 pide tan β muy grande | **no** |
| neutrinos | el más pesado, 6·10⁻⁵ eV; se necesitan unos 0,05 | **no** |
| serie bajo control | grados 8 y 9: la mitad del total | **no** |

La matriz inversa completa de cada bloque de masas está en el cálculo del protón. La masa efectiva de T93 es 7·10¹⁵ GeV, la de T̄92 3·10¹⁶, la de T107 7·10¹⁴, la de T34 3·10¹⁴ y la de T̄91 4·10¹² GeV. T93, T̄92 y T107 cumplen la ventana de `d-couplings`. T̄91 es más ligera de lo que aquella pedía, y aun así el protón pasa, porque en B se acopla menos.

**¿Chocan la ventana y las familias?** Pedí además b y τ por debajo de 0,03, como quiere un Higgs de 125 GeV. En seis minutos el punto C llega a b = 0,17 y τ = 0,03, con las fuerzas en 0,53. Se queda a un factor 6 en el b y seguía mejorando. No veo un choque, pero tampoco un punto que lo cumpla.

## 5. ¿Hay una razón para que la zona controlada no llegue?

**Un obstáculo parcial, visto en los exponentes.** Todos los términos de F(35.0) hasta grado 9 son v12·v41·v74 multiplicado por 1 más productos neutros de vevs. Los de F(102.1) hasta grado 8 son v74·v114 por lo mismo. Hay dos salidas:

1. Los productos neutros suman −1. Entonces ningún término domina y la serie no está ordenada. Es lo que ocurre en los puntos A a F.
2. v12 y v114 son diminutos, del tamaño de los términos de grado 10 o más. Entonces L46 y W tienden a ser ligeras, y eso sube el D que piden las fuerzas.

El punto S explora la segunda. Tiene v12 = 8·10⁻⁵, pero v13 = 0,3 mantiene pesada a W, y L46 solo baja a 10¹⁶ GeV. **Por eso no es una prohibición.** Aun así, la suma de sus productos neutros vale 1,0, y yo pedía menos de 0,5. Con esa suma por debajo de 0,6 y vevs de hasta 0,45, no salió ningún cero en unos nueve minutos. Con vevs de hasta 0,34 fallaron 24 intentos.

**No sé si existe un cero controlado con la ventana.** El programa entero que podría decidirlo (`m15_window_tropical.py`) no tiene solución si solo se usan términos hasta grado 9. Al incluir los de grado mayor no terminó en 120 s.

## 6. Qué es genérico y qué está elegido

* **Genérico:** la familia de ceros de 10 dimensiones complejas. Las exigencias de la ventana son desigualdades. Donde se cumplen con holgura definen una región abierta, no un ajuste. En B el protón queda justo en el borde porque la búsqueda se para ahí.
* **Depende del sorteo:** la posición del punto. Usé tres sorteos de coeficientes.
* **Elegido:** el contenido, la clase de orden 3, los 51 vevs, m_S libre, la pareja Q extra a m_S, el punto en 20 direcciones reales, 1/α = 10 (en F, 8) para los tamaños, el límite de 0,5 para los vevs y la ley de tamaños de los coeficientes sin calcular.
* **Impuesto:** protón, top y fuerzas.
* **Reproducido:** ningún número medido.

**Búsqueda declarada.** Tres sorteos. Por cada uno, uno o varios paseos aleatorios seguidos, de 4 a 20 minutos en total, desde un solo punto. Los pasos van por la familia de ceros, y un programa lineal acerca las fuerzas. Antes hice unos 180 arranques al azar con m_S = 10 TeV. Ninguno cumplió la ventana de forma estable: el mejor quedó en 0,7 y se perdió a grado 9.

## 7. Lo que falta para un cálculo completo

1. Los coeficientes desde grado 5. No usé los valores corregidos de grado 6 de `degree6-audit`.
2. Un punto donde la serie converja, o una suma de los productos neutros.
3. K: normalización de los campos, y las correcciones que puede dar a cada masa.
4. Fuerzas a dos lazos, con umbrales a m_S.
5. Quién rompe la supersimetría a m_S y por qué el Higgs queda ligero.

## Registro propuesto

* R8700 (symbolic, whole numbers): *With all 51 class-0 vevs the 28 F equations of M15 start by degree 7; degree 7 cannot solve two of them, degree 8 can*.
* R8701 (symbolic, one loop): *The forces of a {Q} content meet iff D = d0(m_S) + L + 2W and E = e0(m_S) + W in sums of ln(M_s/m)*.
* R8702 (numerical, drawn coefficients): *M15 has complete zeros of F and D at a cut of degree 8 and 9 with forces within 0.5 and proton decay by d pairs above the limits*.
* R8703 (numerical, drawn coefficients): *At degree 9 one such zero also passes the extra Q pair, at m_S = 8e7 GeV*.
* R8704 (numerical): *Those zeros belong to families of ten complex dimensions*.
* R8705 (numerical): *At those zeros the last two degrees carry about half of every F equation: the series is not controlled*.
* R8706 (numerical, one draw): *The window is reached again at a cut of degree 10 after moving along the zeros; the last degree carries 31 percent*.
* R8707 (symbolic to degree 9 and 8): *All terms of F(35.0) contain v12 v41 v74 and all of F(102.1) contain v74 v114*.
* R8708 (numerical, leading terms of any degree): *A complete zero of M15 with leading terms to degree 44 passes the d-pair proton limits and misses the forces by 1.27*.
* R8709 (numerical, sizes): *The five stored complete zeros of relations-4 all fail p to nu K+*.
* R8710 (numerical, drawn coefficients): *With m_S near 2e6 GeV the extra Q pair puts p to nu K+ below the limit at two of the zeros*.
* R8711 (numerical, leading two loops): *A 125 GeV Higgs allows m_S between 1e5 and 1e9 GeV only with small tan beta*.
* R8712 (numerical): *No zero found meets the window, the light families, the neutrinos and a 125 GeV Higgs at once*.
* R8713 (failed search, no claim of impossibility): *No complete zero with ordered series was found inside the window*.

## Siguiente paso

Poner los valores corregidos de grado 5 y 6 en W y repetir el paseo a grado 9 desde el punto C. Exigir desde el principio b y τ pequeñas, la pareja Q extra y que los dos últimos grados aporten menos de un cuarto. Si el control no baja al mover el punto, M15 no se puede decidir con W cortada.

## Archivos

Desde `agents/opus-5.5-high/scripts`. Prueba: `python m15_window_test.py`.

* [m15_window.py](../scripts/m15_window.py): F, D, matrices de masas, protón, fuerzas y ventana en un solo problema.
* [m15_window_branch.py](../scripts/m15_window_branch.py): ceros con términos de cualquier grado, y el paseo.
* [m15_window_final.py](../scripts/m15_window_final.py): todas las pruebas en un punto, con 70 cifras.
* [m15_window_tropical.py](../scripts/m15_window_tropical.py): términos dominantes por programa entero.
* [m15_window_higgs.py](../scripts/m15_window_higgs.py): m_S y la masa del Higgs.
* Datos: [m15_window_points.json](../data/m15_window_points.json), [m15_window_classes.json](../data/m15_window_classes.json), [m15_window_higgs.json](../data/m15_window_higgs.json).

Los límites del protón son los ya usados en `d-couplings`. Referencias: ninguna abierta en esta tarea.
