**Qué se ha construido:** N30 entero, con el tamaño de sus 30 campos sacado de D = 0 y F = 0. He mirado 36 casos sobre 24 ceros, todos contados, más 6 ceros empujados a mano para bajar el charm.
**Qué predicción cambia:** *N30 pierde el quark down de la familia del top.* Con los tamaños de verdad, ese d se ata a un quark nuevo, a unos 10⁴ a 6 · 10⁵ GeV, y su sitio lo ocupa un primo suyo. De ahí sale V_tb pequeño: 0,2 a 0,3, y se mide 1. El charm sigue 30 a 80 veces pesado. Bajarlo a mano estropea las fuerzas: de 0,4 a 1,3 de fallo. **N30 acierta las fuerzas y falla la escalera de masas. No es nuestro modelo tal como está.**
**Qué es nuevo y qué es comprobación:** nuevo, el cambio de sitio del d, la regla del Higgs ligero a partes iguales y que el tau sale entonces tan pesado como el top en todos los casos. Corrige a build-nine, que decía que los tres d ligeros eran los buenos: solo es cierto con todos los campos del mismo tamaño 0,8. Comprobación: las fuerzas y un solo quark pesado.

# build-n30: las masas de N30 con los valores de verdad

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18370 a R18389 (uso R18370 a R18375), solo propuestas. Un autor, sin lector; nivel árbol y un lazo estimado. *La sección A se escribió y se subió antes de calcular (ce753492) y no se ha tocado. Sus correcciones están en el apartado 1.*

## Para el propietario

**Paso 1. Qué cambia respecto a la última vez.** Antes puse los 30 campos del mismo tamaño. Eso no es un vacío: la energía mínima exige relaciones entre ellos. Ahora cada campo lleva el tamaño que sale de esas relaciones.

**Paso 2. Cuánta libertad queda.** 30 campos complejos son 60 números. Las condiciones quitan 14. De lo que queda, **19 son tamaños**. Los datos que miro son unos 15. *Así que acertar un dato ajustando tamaños no predice nada. Solo vale lo que sale igual en todos los casos.*

**Paso 3. Lo que sale igual en todos.**

1. *Un solo quark pesado*, el top. Su choque no necesita ningún campo.
2. *El charm pesa demasiado.* Sale de un producto de cuatro campos, y haría falta que fuera 30 a 80 veces menor.
3. *El d de la familia del top no es ligero.*
4. *El tau pesa casi como el top* si el Higgs ligero es el que manda la regla del paso 5.

**Paso 4. Cómo se pierde un quark.** N30 tiene tres quarks nuevos zurdos, D, que necesitan cada uno una pareja diestra. Hay seis candidatos: los tres d de siempre y tres primos suyos. Los tres que D elija se hacen pesados; los otros tres son nuestros quarks down ligeros. *Elige la atadura más fuerte:*

    D con los primos:             2000 a 10 000 GeV      (todos los campos a 0,8: 400 000)
    D con el d del top:           10 000 a 600 000 GeV   (todos los campos a 0,8: 5 000)
    D con los otros dos d:        5 a 200 GeV            (todos los campos a 0,8: 20)

Con todos los campos iguales ganaban los primos, y nuestros tres d se salvaban. **Con los tamaños de verdad el orden se da la vuelta, pero solo para el d del top.** Ese se va arriba y queda ligero un primo. *Con cargas no se veía: las cargas dicen qué se puede unir, no cuál unión es más fuerte.*

La consecuencia se mide. El top se queda sin su compañero natural, y V_tb, que dice cuánto se convierte el top en bottom, sale 0,2 a 0,3.

**Paso 5. Quién es el Higgs ligero.** En N30 cada Higgs trae dos dobletes: uno da masa a los quarks tipo up y otro a los tipo down. La misma regla que permite las nueve masas permite también que los dos se mezclen entre sí. Esa mezcla es mucho mayor que lo que los distingue. Entonces el ligero es mitad y mitad:

    Higgs ligero = (H_u + H_d*) ÷ √2

*Es una regla, no un ajuste, y deja un solo Higgs, como el que vemos.* Pero hace que el mismo choque valga para el top y para el tau: salen casi iguales, y el tau medido es 50 veces menor.

**Paso 6. Las dos salidas del bottom y del tau.**

| dividido por el top, en M_R | Higgs solo H_u | Higgs a partes iguales | Hace falta |
|---|---:|---:|---:|
| bottom | 0,0002 a 0,0003 | 0,1 a 0,3 | 0,014 |
| tau | 0,001 | 0,9 a 1,0 | 0,02 |

*La realidad está en medio, y nada en N30 lleva hasta ahí.*

**Paso 7. El charm se puede bajar, pero cuesta.** He empujado a mano los campos que lo hacen y he vuelto a buscar el cero. El charm queda en 0,002 a 0,03, que ya toca el valor bueno, 0,0035. Pero ninguno de los seis casos junta bien las fuerzas: fallo de 0,7 a 1,5. *Yo esperaba que no chocaran. Chocan.*

**Paso 8. Tabla de N30, sin adornos.**

| | N30 | Medido o necesario | Veredicto |
|---|---:|---:|---|
| un solo quark pesado | sí, siempre | sí | reproducido |
| fuerzas, tamaño común 0,45 | fallo 0,04 a 1,7; bien 15 de 24 | menos de 0,5 | reproducido, eligiendo |
| fuerzas, tamaño común 0,6 | 0,10 a 0,47; bien 12 de 12 | menos de 0,5 | reproducido, eligiendo |
| neutrino mayor, eV | 0,001 a 0,04 | 0,05 | algo corto |
| segundo neutrino, eV | 0,00001 a 0,002 | 0,009 | corto |
| up ÷ top | 0,0001 | 0,000006 | 15 a 20 veces pesado |
| charm ÷ top | 0,12 a 0,28 | 0,0035 | falla |
| bottom ÷ top | ver paso 6 | 0,014 | falla |
| tau ÷ top | ver paso 6 | 0,02 | falla |
| V_tb | 0,2 a 0,3 | 1 | falla |
| V_us | 0,9 a 1 | 0,22 | falla |
| Higgs ligero | dos a cuatro con masa negativa | uno | falla, con estimación gruesa |
| quarks nuevos | dos, de 1000 a 20 000 GeV | más de 1000 a 1500 | posible |

**Elegido:** 30 campos, su tamaño común y otros 18 tamaños. **Datos:** unos 15. *No hay ninguna predicción acertada que no dependa de una elección, salvo que solo hay un quark pesado.*

**Paso 9. Qué decisión permite tomar.** No gastar más cálculo en ajustar los tamaños de N30. Lo que falta no es un tamaño: es que el tau y el bottom tengan un motivo para pesar 50 veces menos que el top. El d ya ha enseñado cómo: cambiando de sitio. *Hace falta lo mismo para el leptón del top, y no para las otras familias.*

## A. A mano

φ(k) es el valor del campo k; u(k) = |φ(k)|²; e = 0,0023 es un lazo.

### A1. Cuántos tamaños quedan libres

- 30 campos complejos son 60 números reales. D y F quitan 14: diez cargas, dos de un SU(2) oculto (actúa sobre 20–21, 46–47, 550–551, 562–564, 579–580 y 608–610) y dos de F.
- De los 46 que quedan, **19 son tamaños; uno es el tamaño común.** El resto son fases. `numerical`
- Lo fijo son sumas. Las que importan:

      u52 = u557 + u608 + u610 + u696
      φ557 · φ673 = φ609 · φ696        (en tamaño; los signos se cancelan)

*19 tamaños contra unos 15 datos: ajustarlos no predice nada.* Por eso solo cuenta lo que **no** se mueve.

### A2. Qué producto hace cada masa

- **Top.** Q73 · u34 · H196 y Q99 · u34 · H170, sin ningún campo más. Un solo u, luego un solo quark pesado. *No depende de los tamaños.*
- **Charm.** Q41 · (u263 o u277) · H · φ52 · φ649 · φ673 · φ679. Es el único producto a nivel árbol, igual para los dos Higgs. Por eso iba como x⁴.
- **Bottom y tau.** Con el conjugado del Higgs, solo a un lazo: como mucho 0,0023. Hace falta 0,014. **Ningún tamaño de los campos arregla el bottom por ese camino.**

### A3. Quién puede curar qué

- El charm pide que φ52 · φ649 · φ673 · φ679 baje unas 57 veces. El 52 puede bajar: arrastra a 557, 608, 610 y 696. El 696 y el 557 dan masa a parejas de leptones, así que las fuerzas lo notan algo. El 52 no aparece en las masas de las parejas de quarks. *No veo choque.*
- El 679 también sirve, pero entra en las masas de los d y del Higgs.
- **Charm y bottom no comparten campo.** El bottom depende de otra cosa: de quién es el Higgs ligero.

### A4. El Higgs ligero

Hay cuatro Higgs (1,2,2) de carga 0: 1, 27, 95 y 684. El 196 es el 1 y el 170 es el 27. A primer orden,

    W = H95 · (φ38 · H1 + φ12 · H27)

El 95 se casa con esa suma. **Queda la otra: H_L = (φ12 · H1 − φ38 · H27) ÷ raíz(u12 + u38).** Es una mezcla de 196 y 170, y la fijan dos campos de N30. `symbolic` a ese orden. Después el 684 la alcanza con tres campos, (539 o 568) · 609 · 679: una masa del orden de M · φ³. *Para que quede ligera hay que anular eso con la masa negativa de un lazo.*

### A5. Lo que temo: el bottom tan pesado como el top

H_L tiene dos dobletes: uno da masa a los up, H_u, y otro a los down, H_d. H_u y el conjugado de H_d tienen las mismas cargas del Modelo Estándar. Su matriz de masas es

    | m² + δ     B    |
    |   B     m² − δ  |

- δ nota la ruptura de SU(2)_R. Es del orden de e · v², con v = 10⁻⁵.
- B es un término H_L · H_L. ¿Lo prohíbe la carga? **No: pedir las nueve masas sin v obliga a que H y su conjugado tengan la misma carga, 2 q(H) = 0, y eso permite B.** Es del orden de e · φⁿ.

Luego B es muchísimo mayor que δ, y el ligero es H_u y H_d a partes iguales. El mismo choque da entonces masa al top y al bottom:

    m_b = m_t = m_tau   en M_R

*Las dos salidas son 1 o menos de 0,0023, y el dato es 0,014.* `heuristic`: supone que el término B de un lazo existe con el tamaño que permite la carga.

**Si el ángulo fuera pequeño, ε = 0,014, se curarían tres cosas a la vez:** bottom, tau y V_tb, porque top y bottom usarían la misma Q. Pero ε es una razón entre B y δ, y nada la hace pequeña.

### A6. La salida que sí existe

Que el d derecho de la familia del top se cambie por su primo de (6,1,1), y que la L de esa familia se cambie por un doblete (1,2,2). Entonces el top no se entera y el bottom y el tau pesan menos. *Es lo contrario de mi filtro 4, pero solo para una familia.* N30 tiene los tres d en la misma clase: o se cambian todos o ninguno.

### A7. Qué decide la cuenta

1. Si el charm baja con los tamaños sin estropear fuerzas ni neutrinos: curado, pero elegido.
2. Si B sale permitido y mayor que δ en todos los ceros: **N30 falla por el bottom, y con él todo punto de SU(4) · SU(2) · SU(2) con nueve masas sin v y los d sin cambiar.**

## 1. Correcciones a la sección A

- **A3 decía que no veía choque entre charm y fuerzas. Lo hay.** Con el producto φ52 · φ649 · φ673 · φ679 bajado a 0,002–0,03, el fallo de las fuerzas pasa de 0,42 (mediana de 24) a 1,27 (mediana de 6). `numerical`
- **A4 decía que H_L la fijan solo dos campos, el 12 y el 38.** Vale a primer orden. Con productos de cuatro y cinco campos aparecen masas 1–1, 1–27 y 27–27 de hasta 0,09 M con tamaño común 0,45, y 0,37 M con 0,6. La parte de H_L en el más ligero de los cuatro va de 0 a 0,7. *El Higgs ligero es una mezcla de los cuatro y depende de todos los tamaños.* `numerical`
- **A5 temía m_b = m_t = m_tau.** Es cierto para el tau y no para el bottom, porque el d de esa familia cambia de sitio.
- **A6 decía que N30 cambia los tres d o ninguno.** Falso: cambia uno, justo el de la familia del top. El argumento por cargas no ve los tamaños.

## 2. El d que cambia de sitio

Programa: `scripts/build_n30.py who`. El d de la familia del top es el 37, con las mismas etiquetas derechas que el u 34. Peso 1 quiere decir que es ligero.

| | Peso del d 37 entre los ligeros | Parte de Fᶜ, de 3 | Tres masas menores de quarks d nuevos, GeV |
|---|---:|---:|---:|
| los 30 campos a 0,8 | 0,65 a 1 | 2,65 a 3 | 2 · 10⁵, 2 · 10⁵, 2 · 10⁵ |
| 12 ceros, tamaño 0,45 | 0 a 0,07 | 1,9 a 2,1 | 10³, 10³, 10⁴ a 3 · 10⁵ |
| 6 ceros, tamaño 0,6 | 0 a 0,44; en casi todos 0 | 2,0 a 2,4 | 5 · 10³ a 2 · 10⁴, igual, 4 · 10⁴ a 9 · 10⁴ |
| 6 ceros con charm bajado | 0 a 0,08 | 2,0 a 2,1 | 10³, 10³ a 7 · 10³, 3 · 10⁴ a 4 · 10⁵ |

- Cuatro juegos de números de orden uno en cada caso. `numerical`
- **Quién lo ata** (`swap`). Hay nueve espejos. Seis son pesados: cuatro de (6,1,1) a 10¹⁶ GeV o más, y dos de F̄ᶜ a 10¹⁴ y 10¹⁷ GeV. Quedan tres, 295, 308 y 399, para seis candidatos: 37, 264 y 278 de Fᶜ, y 297, 310 y 401 de (6,1,1). Quitados los seis pesados, las uniones son:

| GeV | con el 37 | con 264 y 278 | con 297, 310 y 401 |
|---|---:|---:|---:|
| los 30 campos a 0,8 | 5 · 10³ | 20 | 4 · 10⁵ |
| 12 ceros, tamaño 0,45 | 10⁴ a 6 · 10⁵ | 5 a 200 | 2 a 4 · 10³ |
| 6 ceros con charm bajado | 4 · 10⁴ a 6 · 10⁵ | 4 a 200 | 2 · 10³ a 10⁴ |

- El 37 llega en dos pasos, los dos a nivel árbol: se mezcla con un quark muy pesado por el campo que rompe la fuerza derecha, y ese se une al espejo por otros dos. Los primos llegan por un lazo. Los dos caminos van como v², así que **quién gana no depende de M_R, solo de los tamaños.** `numerical` para los valores; `heuristic` para la lectura.
- **Las L no cambian:** las tres ligeras son de F, con las dos de Q73 y Q99 dentro, en todos los casos. Por eso el tau sigue atado al top. `numerical`
- *Por qué fallaba la regla de build-nine.* Miraba uniones con un solo campo que rompe. Esta lleva dos, y la de los primos también. **Regla corregida: con dos campos que rompen, comparar las dos uniones, no solo contar.** `heuristic`
- *El protón.* build-nine lo daba a salvo porque los tres d ligeros salían de Fᶜ. Con uno que es de (6,1,1), ese argumento no basta. **La vida de 10³⁷ años de R18288 queda sin apoyo hasta repetirla con estos tamaños.** No la he repetido.

## 3. Masas y mezclas

Mediana sobre los ceros y, entre paréntesis, del 10 al 90 por ciento. ε = 0 es Higgs solo H_u; ε = 1, a partes iguales. Todo en M_R, dividido por el top.

| | 0,45, ε = 0 | 0,45, ε = 1 | 0,6, ε = 1 | charm bajado, ε = 1 | Medido |
|---|---:|---:|---:|---:|---:|
| charm | 0,12 (0,04 a 0,3) | igual | 0,28 | 0,009 | 0,0035 |
| up | 9 · 10⁻⁵ | 1,5 · 10⁻⁴ | 1,7 · 10⁻⁴ | 8 · 10⁻⁵ | 6 · 10⁻⁶ |
| bottom | 1,8 · 10⁻⁴ | 0,11 | 0,34 | 0,03 | 0,014 |
| strange | 1,6 · 10⁻⁵ | 0,009 | 0,03 | 0,004 | 2,8 · 10⁻⁴ |
| down | 7 · 10⁻⁷ | 5,5 · 10⁻⁵ | 9 · 10⁻⁵ | 4 · 10⁻⁵ | 1,4 · 10⁻⁵ |
| tau | 9 · 10⁻⁴ | **0,88 (0,8 a 1,0)** | **1,0** | **0,89** | 0,02 |
| mu | 5 · 10⁻⁵ | 0,12 | 0,31 | 0,01 | 0,0012 |
| e | 3 · 10⁻⁶ | 1,2 · 10⁻⁴ | 1,5 · 10⁻⁴ | 7 · 10⁻⁵ | 5,6 · 10⁻⁶ |
| V_tb | 0,18 | 0,10 | 0,33 | 0,65 | 1 |
| V_us | 0,97 | 0,99 | 0,91 | 0,32 | 0,22 |
| V_cb | 0,58 | 0,32 | 0,62 | 0,05 | 0,04 |
| ν₃, eV | 0,004 | 0,002 | 0,006 | 0,0005 | 0,05 |
| ν₂, eV | 1,1 · 10⁻⁴ | 6 · 10⁻⁵ | 2,5 · 10⁻⁴ | 10⁻⁶ | 0,009 |

- **Lo que no se mueve:** un quark pesado; M_R entre 8 · 10¹² y 2 · 10¹³ GeV; charm por encima de 0,03 en todos los ceros sin empujar; tau de 0,8 a 1 con ε = 1; bottom y tau por debajo de 0,0023 con ε = 0.
- **Lo que se mueve mucho:** las fuerzas (0,04 a 1,7), los dos neutrinos (un factor 10 a 30) y las mezclas. *No son predicciones.*
- El bottom, ¿a nivel árbol o a un lazo? Con ε = 0, a un lazo. Con ε = 1, a nivel árbol, con el choque del H_d.
- **b contra tau en M_R.** La igualdad de SU(4) se rompe aquí, porque el bottom ya no lleva el d de la familia del tau. Con ε = 1 sale b ÷ tau de 0,1 a 0,3; el dato es 0,7. Con ε = 0 mis números al azar de quarks y leptones son independientes, y el 0,2 que sale no prueba nada.
- El caso *charm bajado* con ε = 1 es el que mejor ordena las mezclas. Pero falla el tau, fallan las fuerzas y el neutrino queda 100 veces corto.
- **Pasan a la vez fuerzas, charm y neutrinos: 0 de 42 casos.** Fuerzas y neutrinos sin charm, 2 de 42.

## 4. El Higgs ligero

- **Por qué mitad y mitad.** El término que mezcla H_u con H_d* no necesita ningún campo que rompa la fuerza derecha, en los 16 cruces entre 1, 27, 95 y 684. `symbolic`, por cargas. Su tamaño, un lazo por el producto de campos, va de 10⁻⁶ a 3 · 10⁻⁴ M² con tamaño 0,45. Lo que distingue a los dos es del orden de 0,0023 · v², unos 10⁻¹² M². Gana la mezcla en los 24 ceros. `heuristic`: no he calculado ese lazo.
- **El otro doblete** queda en 5 · 10¹⁴ a 10¹⁶ GeV. *Un solo Higgs a baja energía.* `heuristic`
- **Cuánto hay que afinar.** La masa al cuadrado del Higgs, entre M², es 6 · 10⁻³². Nada en N30 la da. Es el mismo ajuste del Modelo Estándar.
- **Y aquí hay algo peor que un ajuste.** La masa al cuadrado de un lazo en el punto vacío es −0,050 M². A nivel árbol, con tamaño 0,45, la menor de las cuatro va de 10⁻⁷ a 0,003 M² y de dos a cuatro de los Higgs se quedan por debajo de 0,05. *Quedarían varios con masa negativa, rompiendo la fuerza débil a la escala de la cuerda.* Con 0,6 quedan de uno a dos. Hacen falta campos grandes, de 0,6 o más. `heuristic`: uso para los cuatro la masa de un lazo del 1 y del 27, y en el punto vacío.

## 5. El campo 99 y los otros conjuntos

- El último envío de build-phi4 (912f5a77) no da todavía la masa de un lazo del 99. Su resultado del punto de 35 campos es que los escalares del sector de la división tienen masas de los dos signos. *La pregunta del 99 sigue abierta.*
- Si el 99 muere, he mirado los 33 conjuntos que pasan la regla de los tres neutrinos (los 6 de siempre están dentro):

| Escalares de color con masa negativa y sin pareja | Conjuntos |
|---|---:|
| 99, 450 y 669 | 15 |
| 450 y 669 | 9 |
| solo 99 (las copias de N30) | 6 |
| ninguno | 3 |

- **Los 3 sin ninguno** tienen 46 campos, rompen 11, 101 y 451, y el Higgs es 526 o 246. Por cargas cambian solo el d de la familia del top, pero cambian las tres L.
- *Pero no son vacíos.* He buscado ceros de D y F desde 28 puntos de partida sin S y 12 con S. Con S ninguno los deja todos encendidos. En los 20 ceros que he listado se apagan unos 30 campos, y lo que queda ya no da las nueve masas con los tres neutrinos. En todos menos uno vuelve además el 99 o el 669; en ese uno, el 450. `numerical`, no es una prueba.
- **Respuesta: si el 99 muere, ninguno de los 33 lo sustituye.** N30 está solo.

## 6. Límites

- Nivel árbol. Los números de orden uno son al azar entre 0,5 y 1,5; los de up, down y leptones son independientes, aunque SU(4) y SU(2)_R los atan. *El 0,88 del tau no sufre: viene del choque del top, que es exacto.*
- Cada producto de campos cuenta con coeficiente de orden uno y hasta cinco campos. Con tamaño común 0,6 hay campos de hasta 1,4, y los productos largos ya no son pequeños. Las cifras de 0,6 son menos fiables que las de 0,45.
- 24 ceros, de 40 puntos de partida de los que 37 acaban con todo encendido. Son una muestra, no el espacio entero. Las medianas dependen de cómo se sortea el punto de partida.
- Nada fija el tamaño común. Es trabajo de build-phi4.
- No rehecho: la vida del protón ni las masas de los escalares con estos tamaños.
- **Frases que esto contradice:** ninguna nueva. Sigue sin haber supersimetría de espacio-tiempo.

## 7. Títulos propuestos

- **R18370** (`numerical`): el espacio de ceros de D y F de N30 tiene 46 direcciones reales y 19 tamaños libres.
- **R18371** (`numerical`): con los tamaños de D = F = 0, el d de la familia del top se ata a un quark nuevo (10⁴ a 6 · 10⁵ GeV) y uno de los tres d ligeros es de (6,1,1). Corrige la parte de R18283 que dice que N30 conserva los d de Fᶜ.
- **R18372** (`numerical`): en N30 el charm no baja de 0,03 veces el top en 36 casos; bajarlo a mano sube el fallo de las fuerzas de 0,4 a 1,3.
- **R18373** (`heuristic`): permitir las nueve masas sin campos que rompan obliga a que H_u y H_d* se mezclen a partes iguales; queda un solo Higgs ligero.
- **R18374** (`numerical`, apoyado en R18373): con ese Higgs el tau pesa de 0,8 a 1 veces el top en M_R en N30.
- **R18375** (`numerical`): de los 33 conjuntos de 9:0 con tres neutrinos protegidos, 30 tienen un escalar de color con masa negativa y sin pareja, y los 3 restantes pierden unos 30 campos al exigir F = 0.
- **R18288 necesita nota:** su argumento usaba que los tres d ligeros fueran de Fᶜ.

**Líneas para el mapa.** 9:0, N30 · rebajado: fuerzas sí, escalera de masas no · el d del top cambia de sitio y el tau sale como el top. 9:0, conjuntos de 46 campos · cerrados · F = 0 los vacía.

## 8. Siguiente paso exacto

Buscar en 9:0 un punto con **una unión que cambie de sitio la L de la familia del top y solo esa**, igual que aquí pasa con el d. Concretamente:

1. Hacer con los leptones lo mismo que `swap` hace con los d: qué dobletes espejo quedan sin pareja pesada y cuánto los atan la L 69, la L 95 y los dobletes (1,2,2), con dos campos que rompen.
2. Ver qué tamaños de N30 darían la vuelta a ese orden solo para la L del top. *Es una pregunta sobre dos o tres productos, no una búsqueda.*
3. Si existe, repetir `run` con ε = 1. El tau bajaría como ha bajado el bottom. **Si ningún tamaño lo consigue, N30 queda descartado por el tau.**

Programa: [build_n30.py](../scripts/build_n30.py). Datos: [build_n30.txt](../data/build_n30.txt).
