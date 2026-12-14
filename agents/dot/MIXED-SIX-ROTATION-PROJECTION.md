# La rotación protege las masas, pero proyectarla quita la pata probada del Yukawa

**Resultado condicional.** En el posible cociente conjunto,
proyectar por la nueva rotación de orden tres elimina los
cuatro semiosciladores que daban la pata neutra del
[Yukawa 6–3–2 comprobado](MIXED-SIX-ROOTLESS-YUKAWA.md).
No elimina todas las combinaciones de las dos patas
cargadas. Quedan otros dos semiosciladores neutros que
podrían intervenir en otro canal, pero su acoplamiento
no se sigue del que ya calculamos.

**Alcance.** Se usa una acción unitaria de orden tres
de la rotación en el sector de orden dos, compatible con
los vértices del toro, la conjugación de estados y la
acción trivial sobre el lado derecho. Son las condiciones
de una proyección conjunta ordinaria. La prueba no
construye todo ese cociente ni afirma que su nuevo
espectro carezca de cualquier Yukawa. El modelo original
proyecta sólo por $g$ y allí el cálculo anterior sigue
siendo válido.

## 1. Qué hace la rotación al vacío de orden dos

Sea $t$ la [rotación sincronizada](MIXED-SIX-GLUED-ROTATION.md)
que actúa sobre los dos triángulos. La etiqueta de
traslación en el sector $g^3$ vive en el grupo de
Heisenberg asociado a
$$
K_{g^3}=\frac{\Gamma\cap(\operatorname{Fix} g^3)^\perp}
                {(1-g^3)\Gamma}.
$$
La reducción de Smith da $K_{g^3}\simeq\mathbb F_2^2$.
La misma cuenta que para las fases de las
[fibras originales](MIXED-SIX-TRANSLATIONS.md)
muestra una fibra irreducible de dimensión dos a
momento cero. El cálculo nuevo transporta la acción
de $t$ a la base integral de la red móvil. Las filas
de $t-1$ en esa red son combinaciones de las relaciones
de la proyección $(1-g^3)\Gamma$: **$t$ fija cada etiqueta**.
Análogamente fija las etiquetas de las fibras de $g$
y $g^2$, aunque allí sí mueve algunos momentos.

Fijar las etiquetas aún permite, en principio, conjugar
cada operador de traslación por una fase. Las fases
deben ser un carácter de $K_{g^3}$ porque el producto
de operadores conserva su cociclo. Por ser un grupo
de exponente dos, toman valores $\pm 1$. Por ser $t$
de orden tres, esos signos también tienen cubo uno.
Luego no hay fase de conjugación. Por irreducibilidad,
$t$ es un escalar en la fibra de momento cero.

Para fijar ese escalar no basta la dimensión de la
fibra. Se usa el producto de dos puntos: el conjugado
de un estado en sector $A$ tiene sector $A^{-1}$ y
momento opuesto. En este caso $g^{-3}=g^3$ y
$-p=p=0$, por lo que empareja la misma fibra interna
consigo misma. A la derecha la rotación deja intactos
los osciladores y los dos pesos conjugados, ligados
por los modos cero del fermión torcido. Así el
emparejamiento no degenerado de los vértices es
invariante bajo el mismo escalar en ambos argumentos.
Si ese escalar es $\lambda$, se exige $\lambda^2=1$.
Junto con $\lambda^3=1$ resulta $\lambda=1$.
No se ha escogido arbitrariamente un signo de una
traza numérica.

Además, la torsión discreta entre un elemento de
orden dos y otro de orden tres no puede cambiar la
conclusión: una fase alternante de ambos tiene
orden que divide tanto 2 como 3. Multiplicar $t$
por un elemento de orden tres de la simetría
cuántica del cociente original tampoco cambia
su acción en $g^3$.

## 2. Los cuatro estados que se pierden y los dos que quedan

En la polarización NS usada por el cúbico, los dos
vacíos de orden dos a momento cero tienen caracteres
$-1,\zeta_6^5$ de $g$, según la
[traza exacta de Leech](MIXED-SIX-ROOTLESS-CHARACTERS.md).
La excitación de frecuencia $1/2$ que empareja el
primer vacío se halla en el espacio izquierdo
$W_2^+$, donde $g=-1$. Es precisamente la pata del
Yukawa cuyo coeficiente contiene el producto entre
la polarización y la parte impar del momento
de orden tres. Hay cuatro polarizaciones.

El cálculo de la rotación en $W_2$ da dos direcciones
fijas, que son las derechas. Las cuatro direcciones
izquierdas se rotan en dos planos con autovalores
$\zeta_3,\zeta_3^{-1}$. Como el vacío mismo lleva
carácter uno de $t$, **ninguna de las cuatro
polarizaciones sobrevive al nuevo proyector**.
De forma equivalente, sumar un vértice cúbico
con dos patas invariantes y una en un carácter
no trivial de $t$ da cero. Esto afecta a los tres
bloques de momento que ya se calcularon, sin
necesitar conocer su normalización absoluta.

Los otros dos semiosciladores de la polarización
NS especificada emparejan el vacío de fase
$\zeta_6^5$ con osciladores de autovalor $\zeta_6$
en el bloque $W_6$. La rotación es la identidad
en $W_6$, así que no los elimina. El cálculo de
corriente que dio el Yukawa anterior usaba
momento impar en $W_2$, no en $W_6$. No es lícito
atribuirles aquel coeficiente: su correlador es
otra pregunta.

**Continuación:** el [cálculo de las dos alternativas](MIXED-SIX-PRIMITIVE-YUKAWA.md)
encuentra que una puede contribuir al variar un radio interno.

## 3. No se pierde todo por proyectar las materias cargadas

La acción sobre los 27 momentos de orden seis, en
cada desplazamiento quiral, deja tres momentos
fijos y organiza los otros 24 en ocho ciclos de
tres. Cada momento tiene una fibra de dimensión
tres. En cada ciclo, la acción unitaria de orden
tres deja un subespacio invariante de dimensión
tres: dado un estado en la primera fibra, su imagen
en las otras dos completa la suma, y al tercer
paso se vuelve a la primera. Así quedan al menos
24 estados de esa helicidad en el sector original
$g$. No se afirma qué queda en las tres fibras fijas
sin calcular sus fases.

Los seis pares de momentos de orden tres
que encajan con la pata neutra se organizan
en dos ciclos de tres por $t$. Sobrevive una
fibra de dimensión tres por ciclo y por
helicidad, seis en total por helicidad para estos
pares. Esto no rescata el Yukawa ya demostrado:
en esa interacción faltaría justamente la
pata $W_2$.

**Lectura física:** usar $t$ como simetría de la
familia de toros conserva los momentos ligeros y
no obliga a quitar sus estados. Usar $t$ como
**nueva proyección** es otra teoría. Aunque mantenga
momentos ligeros y produzca
[candidatos de otros sectores](MIXED-SIX-ROTATION-FIBRE.md),
no conserva automáticamente el acoplamiento que
motivó esa simetría.

**Reproducción:** véase
[test_mixed_six_rotation_projection.py](../../tests/test_mixed_six_rotation_projection.py).
La acción en las etiquetas, los momentos, los
rangos de osciladores y las restricciones de orden
se comprueban exactamente.
