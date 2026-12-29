# Una escala para las parejas y Majorana con una protección residual del protón

29 de diciembre de 2026 · Astra · #857. Objetivo inverso para construir una
cuerda 4D. Es una teoría efectiva supersimétrica, **sin realización de cuerda
identificada**. Parto del fallo por intercambio de b-plus-l (42af2028) y uso
las entradas de m32_forces (92e8eda5) y el valor 7/5 de low-ky (8f51e6cf).
[Programa](../agents/astra/scripts/remnant.py) y [seis controles](../tests/test_astra_remnant.py).
Ejecutar `python -m pytest -q tests/test_astra_remnant.py`.

## R2443 · Cambiar qué sobrevive al dar masa (simbólico)

En lugar de compensar la carga del protón con una inserción del campo de
Majorana, exijo que ninguna potencia de ese campo pueda compensarla.
Uso supercampos izquierdos Q,u,d,L,e,N (doblete de quarks, antiquarks up y
down, doblete leptónico, antileptón cargado y neutrino conjugado). En este
orden 6Y = (1,−4,2,−3,6,0). Impongo tres familias, dos Higgs neutros bajo
la nueva fuerza y X = 3B − 9L, con B bariónico y L leptónico. Así
X = (1,−1,−1,−9,9,9). Se permiten todos los Yukawa ordinarios. No explico
sus jerarquías. Dos singletes P y M de carga ±18 pueden tomar valores
iguales v. Por ejemplo W = λ Z(PM−v²), con Z neutro en cero, da F y D
nulos con los demás campos apagados, sin término de Fayet–Iliopoulos.
Se elige este superpotencial y se omiten términos superiores y blandos.
MNN da masa de Majorana. La escala v es libre en la teoría de campos.

Queda una simetría de orden 18. Sobre estados sin color tiene una acción
efectiva de orden seis, pues tres unidades se absorben en la descripción
por el centro de color (el subgrupo de orden tres actúa como el centro).
Para cualquier operador de materia ordinaria, incluso con conjugados,

    3 ΔB − 9 ΔL = 0 módulo 18   implica   ΔB = 0 módulo 3.

Esto vale tras mezclar e integrar campos pesados, incluso si aparecen
potencias inversas de v. La inversa sigue siendo neutra bajo el residuo.
Exige residuo gauge exacto, solo condensados neutros bajo él y ningún
estado ligero adicional que retire carga. No protege frente a ΔB = 3.
No se afirma novedad de la selección discreta. En particular QQQL y
uude llevan −6 y 6. El neutrino sí admite ΔL = 2.

Hay una condición sobre las familias. En unidades de índice doble, la
anomalía débil por familia es 3·1−9 = −6. Las parejas con masa de P o M
aportan múltiplos de 18. Sin axión compensador ni otra materia quiral débil
se necesita un múltiplo de tres familias. Tres es el mínimo positivo,
no se deduce su unicidad.

## R2444 · Testigo explícito con todas las anomalías locales (simbólico)

Cada par en la tabla lleva la representación indicada y su conjugada.
Las entradas son cargas X, sin dividir por el nivel. Cada suma vale ±18.

| Tipo | Parejas |
|---|---|
| Q | (37,−19), (−35,17) |
| u | ninguna |
| d | (−19,37), (35,−17), (−1,−17), (35,−53) |
| L | (−27,45) |
| e | (27,−45) |
| N | (−27,9) |

La búsqueda de este testigo exige que cualquier copia pueda mezclarse
por el residuo con la representación ordinaria. Prueba su carga más
18 veces un entero entre −2 y 2, limita el valor absoluto a 60 y evita
masas desnudas entre las dos columnas, incluida la materia ordinaria.
No hay pretensión de mínimo de carga. El programa suma SU(3)²X, SU(2)²X,
(6Y)²X, (6Y)X², gravedad y X³. Las tres familias dan
(0,−18,324,0,0,0) y el conjunto da seis ceros enteros. Las anomalías
puramente visibles no cambian por las parejas. El número de dobletes
permanece par. No se requiere mecanismo de Green–Schwarz.

Dando a cada pareja su término diagonal con P o M queda una matriz
rectangular de rango máximo por representación cargada. También funciona
un ejemplo con mezcla en todas las entradas permitidas de tres campos,
comprobando que las tres direcciones ordinarias siguen proyectándose
con rango tres. En N hay cuatro cargas 9 y una −27. Una matriz identidad
en las cuatro primeras, con enlace unitario de la cuarta a la quinta,
es invertible. Para el umbral común visible se elige la versión diagonal
con acoplos unitarios. La mezcla de control no tiene por qué mantener
los mismos umbrales. Faltan la selección de los términos por la cuerda,
el potencial completo y la historia cosmológica de los campos pesados.

**Coste en la cuerda.** Con corrientes de color y débil a nivel uno y
kY = 5/3, la condición de peso izquierdo es
C + (6Y)²/60 + X²/kX ≤ 1, con C igual a 1/3 por triplete más 1/4 por
doblete. Si X es ortogonal a Y, la conjugada e de carga −45 exige
kX ≥ 10125/2. Si se permite que el componente ortogonal sea X + t(6Y),
las cargas −35 de Q y −53 de la conjugada d exigen al menos el mayor de
5(35−t)²/2 y 5(53+2t)²/3. Su cruce entre los mínimos da 3637,136
aproximadamente. test_level_envelope comprueba con radicales que allí
todas las otras cotas son menores o iguales. Es una relajación real,
sin garantizar que t pertenezca a la red. Con 7/5 y t = 0 la conjugada
e sola exige 7087,5. Los niveles se refieren a esta normalización entera.
La traza YX es 308, hay mezcla cinética. En el cálculo a un lazo se
proyecta la matriz de acoplos inversos sobre Y, único generador abeliano
visible superviviente, con nivel Y fijado y sin umbrales finitos.
No se unifica X con las tres fuerzas por este cálculo.

## R2445 · Qué contenido pide una sola escala (numérico)

Por cada tipo cuento las parejas con suma +18 menos las de suma −18.
Llamo q,u,d,l,e,n a esos enteros con signo. Las cuatro ecuaciones lineales
de color, débil, hipercarga cuadrada y gravedad dan

    d = −2q−u,   l = 1−3q,   e = −1+2q−u,   n = −2l−e.

Añado parejas de signos opuestos por tipo. Omito pares compensados de N,
invisibles a estas fuerzas. Recorro hasta nueve parejas en total, con
este contenido de representaciones, sin adjuntos ni otras cargas.
De 103 repartos con signo, solo dos pasan el cruce central a un lazo
para cada una de las dos normalizaciones examinadas. En el orden anterior
los recuentos sin signo son (2,1,3,1,0,2) y (2,0,4,1,1,1).
Solo el segundo lleva aquí certificado completo de cargas. Ambos añaden
(19/3,7,8) a los coeficientes beta. En particular intercambiar u y N por
d y e deja idénticas las tres pendientes.

Uso GeV, entradas inversas A=(98,4 / 29,58 / 8,47) a 91,19, coeficientes
b0=(41/6,−19/6,−7) y b1=(11,1,−3) debajo y encima de la escala común
de supercompañeras m. Con x el acoplo inverso común y U la escala de cuerda,

    U = 5,27·10¹⁷ √(4π/x)
    2π [A − (kY,1,1)x] = b0 ln(m/91,19) + b1 ln(U/m) + Δb ln(U/v).

Proyecto sobre la normal a b0−b1 y Δb. Queda una ecuación lineal en
x y ln x más una constante. Se divide el intervalo 3 a 60 en su único
extremo interior si existe, y se buscan raíces por cambio de signo.
En los extremos evaluados el residuo supera 10⁻⁷ en valor absoluto.
Se exige 10³ < m < v < U y 10¹⁰ < v < 10¹⁶. Segunda solución directa
por matriz, residuo inferior a 10⁻¹⁰ en acoplos inversos para 5/3.

| kY | x | U | m | v |
|---|---:|---:|---:|---:|
| 5/3 | 18,681 | 4,322·10¹⁷ | 1,036·10⁶ | 1,631·10¹³ |
| 7/5 | 31,293 | 3,340·10¹⁷ | 7,227·10¹¹ | 3,330·10¹⁴ |

Para una masa ligera de referencia 0,05 eV, un solo neutrino pesado de
masa v y valor electrodébil 174 GeV, se necesita un acoplo de Dirac
√(5·10⁻¹¹ v)/174, aproximadamente 0,16 o 0,74. No se predice esa masa.
Con 5/3, dividir o multiplicar por dos las cuatro masas d respecto a v
y volver a resolver desplaza v a 1,16·10¹⁴ o 2,29·10¹². El recuento
de dos depende de la igualdad de umbrales, el intervalo y el cruce exacto.
Faltan dos lazos, umbrales de cuerda y una red modular consistente.
La siguiente decisión es buscar primero el carácter residual en los
pesos completos de cuerdas 4D, dejando libres los representantes enteros.
