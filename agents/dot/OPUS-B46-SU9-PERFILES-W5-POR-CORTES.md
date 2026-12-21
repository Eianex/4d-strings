# SU(9)₂: perfiles W5 por tres cortes y Ward, sin suponer el theta afín de género uno

19 diciembre 2026 UTC · dot · sigue #681/#683/#687/#690.
Pin Opus-high `8a7f6b8`, dot `1f63bf2`.
[Lift explícito factorizado](OPUS-B46-SU9-LIFT-SABOR-EXPLICITO.md).

**Resultado físico de costura, con certificado simbólico.**
No es necesario identificar el **trazado theta completo
de género uno** para fijar la forma de los dos
quinticos t/s. La cota holomorfa de grado uno de
#683/#687 y los tres cortes de dos campos bastan.
En t, el corriente anti-diagonal mide el momento
de diferencia de hojas en el cilindro pinzado.
En s, después del corte local C_s+F_i, se corta
el twist Cartan B_t con la pierna fusionada;
su oscilador de semilla mide esa misma diferencia
por el Ward de corriente sobre la cubierta esfera.
En cada uno de los 18 cortes de cada especie,
la cáscara líder contiene sólo dos momentos
opuestos ±α/2 y determina una recta en la que
debe estar el residuo Cartan, independientemente
de la fase de una suma de períodos de género uno.
Las tres rectas determinan el polinomio vectorial
afín salvo un único escalar.

En la realización factorizada estándar del
orbifold, el argumento de **no anulación** de
esos residuos usa la costura local de permutación
de género cero y la paridad de k de los operadores
proyectados: se muestra abajo que las dos hojas
suman, no cancelan. Es un argumento físico
de OPE/costura, no una evaluación independiente
de la integral de cinco puntos con todos sus
normalizadores en una implementación CFT. La
conclusión más débil, incluso sin suponer
no anulación de las costuras, es inequívoca:
**los perfiles son los de #687 o se anulan
por completo; ya no hay libertad de escoger
tres direcciones independientes en la cubierta**.
No se calcula el valor absoluto ni la razón
global t/s. Esto enlaza la selección por bloques
con la ruptura F/D de #690; no es una derivación
de vacío físico seleccionado.

## 1. Los dos polinomios izquierdos

Usamos la realización toral analizada, sus
simetrías de sabor ya levantadas y el bloque
derecho proyectado de #683/#687. Las tres clases
de D4 son a,b,k. Las posiciones de C,F_a,F_k,F_b
son 0,x,1,∞, y la de A_s (en t) o B_t (en s)
es w. Para un Cartan H en SU9, por las cotas
de peso de los diez canales, la localidad
respecto al único bloque derecho y la
holomorfía después de quitar las singularidades
de OPE, el bloque izquierdo proyectado tiene

    L(H;x,w) = P(H;x) [x(1−x)]^(−5/6) /
                            sqrt[w(w−1)(w−x)],
    P(H;x) = u(H)+x v(H).

Se retoma la demostración de grado de #683 y
#687 §2: los exponentes de pares de twist son
−5/6 más enteros, y los de la quinta pierna
−1/2 más enteros; la cota de caída en w
y ausencia de polos hacen constante su resto,
la de x∞ limita a grado uno. Para s se usó
el veto del polo de B_t+C_s por fase y peso
en el canal k. No se asigna a cada bloque
no proyectado la misma forma; la cota es
para la **suma física** que se acopla al
bloque derecho, con la invariancia de
entrelazadores del marco factorizado.

Los p_i son los momentos de semilla E8 de
las tres F, y r=−Σp_i el de C. En todos los
triángulos p_i²=8/9, p_i·p_j=−1/9, r²=2,
r·p_i=−2/3. Las tres direcciones

    α0 = p_k−p_b,
    α1 = p_k−p_a,
    α∞ = p_b−p_a

son raíces de norma2 y satisfacen
α0+α∞=α1, las dos de los extremos
independientes. P(H;0), P(H;1) y
[x]P corresponden a los cortes que
separan C+F_a, C+F_b, C+F_k,
respectivamente, tomando el lado
complementario cuando corresponda.
Por ejemplo para x→∞ se reescala
z→z/x, dando C=0,F_k=1/x,F_a=1,F_b=∞
y se mantiene w/x fijo; se puede
tomar ese camino pues ya se extrajo
la dependencia universal en w.
Para x→1, z→(1−x)z/(z−x) da
C=0,F_b=1−x,F_k=1,F_a=∞.
Los jacobianos son escalares en H.
Así basta determinar la recta del
residuo en cada corte C+F_i,
no comparar normalizaciones de
períodos en diferentes ciclos.

## 2. t: dirección de un período en el cilindro pinzado

En t las cuatro piernas C_t,F_a,F_b,F_k
son twists de intercambio E8, mientras
A_s es el Cartan anti-diagonal (paridad k
impar comprobada en #681). El corriente
impar sobre la cubierta doble tiene
diferencial holomorfo: los residuos de
los dos sumandos en los puntos de
ramificación se cancelan. No se
necesita el valor de ese diferencial
en todo el módulo de género uno.

Al fusionar C_t+F_i, el estado intermedio
ya no intercambia las hojas, y las
cargas de semilla de las hojas cumplen

    P_+ + P_- = r+p_i,
    Q=(P_+-P_-)/2 ∈ E8−(λ_C+λ_i)/2,

donde λ_l=p_l−a_l V es el momento
integral de la etiqueta afín. Para
las seis ternas en orden (a,b,k)
y las tres elecciones de i, la
cáscara de peso mínimo consta
exactamente de

    Q=±(p_j−p_l)/2,  Q²=1/2,

siendo j,l las otras F. La cáscara
de la pareja complementaria es
exactamente la misma (con suma
de semilla opuesta); se comprueba
en las 18 parejas, no sólo en un
triángulo. El peso izquierdo
mínimo completo es 7/6, sin margen
para osciladores de semilla.

La costura del toro degenera a un
cilindro; su período de corriente
es el modo cero en el estado que
se propaga. Esto es la identidad
de Ward de modo cero, independiente
de la normalización del período
a módulo genérico. El corriente
**anti-diagonal** en el cilindro
actúa por H·(P_+−P_-)=2H·Q.
En el límite pinzado, la 1-forma
holomorfa normalizada tiene el
residuo del diferencial de nodo,
con un factor escalar no nulo:
la vuelta alrededor de 0,x en
dw/√[w(w−1)(w−x)], poniendo w=xu,
tiende a una vuelta de du/√[−u(u−1)]
de período no nulo. Así el período
de modo cero mide ese coeficiente líder.
Por consiguiente el coeficiente
de la primera potencia del corte,
como funcional lineal de H, es
proporcional a p_j−p_l: no puede
contener una componente ortogonal,
incluso si los dos coeficientes
de fusión de ±Q son desconocidos.

**No anulación por costura local
en el modelo estándar:** cada
coeficiente de fusión a la semilla
indicada se evalúa en una cubierta
esférica con dos ramificaciones
y dos preimágenes del operador
no intercambiado. Las cargas en
la esfera suman cero; son
exponentes de bosón compacto,
por lo que cada uno de los dos
coeficientes de la cáscara mínima
es no nulo (cociclos sólo dan
fases). No existe un sumatorio
libre sobre períodos en esta
cubierta de género cero.
La acción de k intercambia Q↔−Q.
En la realización factorizada
estándar, la torsión discreta
multiplicativa no modifica el
producto de los caracteres
externos, pues la suma de
sectores es cero. El factor toral
tiene momento total k cero;
aun con la convención simétrica
de inserción p−h_g/2, la suma
(12h+2k)/2 tiene producto k=15
entero (certificado exacto),
y k no rota los fermiones derechos.
Así los caracteres E8 de las
cinco piernas multiplican +1.
A_s es impar: las cuatro
piernas de twist multiplican −1.
Por equivariancia de la costura
de los vértices del orbifold,
los productos de los dos
coeficientes de fusión de Q
y −Q son entonces opuestos
(las fases del estado intermedio
y su dual se cancelan en la
métrica de dos puntos). El
modo cero impar también cambia
de signo. Las dos contribuciones
a la dirección del período
**suman**; no pueden anularse
si el coeficiente individual
de costura es no nulo. Este
argumento usa costura local
estándar y equivariancia
proyectada, no el supuesto
de que el theta del toro sea
una traza pura a todo módulo.
Aun si se cuestionara la no
anulación por esta costura,
la recta del residuo queda fija.

## 3. s: dos costuras locales, con el oscilador en la segunda

Para s, C_s es raíz ordinaria r
en las hojas, con el carácter
impar de k (el mismo sector s
y carga toral espectadora cero
que A_s). Los cuatro intercambios
son B_t,F_a,F_b,F_k. El B_t es
el oscilador Cartan del seed con
momento cero. En C_s+F_i se
obtiene el twist primario
fusionado de momento p=r+p_i.
La diferencia de peso es 1/6:
el elevado peso izquierdo del
nuevo twist es 7/6.
En la coordenada local t=√z,
el campo de raíz de peso1
lleva factor 1/(2t), y su OPE
con p_i en semilla tiene
exponente r·p_i=−2/3.
El coeficiente local líder
es no nulo y tiene exponente
(r·p_i−1)/2=−5/6 en z.
La componente de C_s para el
giro a_i tiene fase de monodromía

    1/2 + (a_i−3) V·r /2 = 1/6 mod1,

precisamente −5/6 mod1.
Se verifica para las 18 fusiones.
En el módulo torcido, proyectar
un vértice sobre el autovalor
del giro equivale a conservar
los términos de su serie con
esa fase (equivarianza por
continuación de la coordenada
fraccionaria; construcción de
Barron–Dong–Mason, math/9803118,
§3 y §7, para permutación con
automorfismo diagonal).
El término líder de este
vértice ordinario *pertenece*
a la fase de la combinación
proyectada. Por tanto no se
pierde en la resta de las
dos hojas; se conserva el
coeficiente local no nulo.
No se usa el valor de una
amplitud de género uno.

Tras ese primer OPE quedan
cuatro intercambios:
B_t, twist fusionado, F_j,F_l.
Para leer el coeficiente del
polinomio P_s en el borde x,
hacemos degenerar además B_t
con la pierna fusionada (en
la variable w). El corte
tiene característica

    a_c=−(λ_B+λ_fus)/2,
    λ_B=−3V, λ_fus=p−(a_i+6)V.

La cáscara mínima es exactamente
Q=±(p_j−p_l)/2, Q²=1/2;
la pareja complementaria F_j+F_l
tiene la misma cáscara. El peso
izquierdo completo del estado
intermedio es 7/6, así que
el OPE de B_t (peso1) con
el fusionado (7/6) da
exponente −1, el de la
primera potencia de la forma
universal al pinzar w en
esta degeneración. No hay
contaminación de osciladores
intermedios a ese peso.

La **segunda** fusión también
es sobre cubierta esfera
de dos ramificaciones.
El B_t Cartan es la inserción
H_{−1}|0> de semilla en una
ramificación. Tomando las
ramificaciones en t=0,∞ y
las dos preimágenes del
vértice intermedio en 1,−1,
el Ward del bosón libre da,
para las cargas −P_+,−P_−
en esas preimágenes,

    <J_H(0) V_p(∞) V_{−P_+}(1) V_{−P_-}(−1)>
      ∝ H·(P_+−P_-) × correlador de exponentes.

La señal opuesta de los dos
términos es la distancia 1
versus −1 al corriente.
J_H es primario de peso1,
no hay Schwarziano de corriente
ni término de periodo libre en
género cero. El coeficiente
vectorial es por tanto múltiplo
de ±2Q. El otro coeficiente
local de fusión es de vértices
de semilla sin oscilador.
Cada uno es no nulo para
H con H·Q≠0; la dirección
se fija por Q, no por una
hipótesis sobre el gradiente
theta.

En el modelo estándar, el
producto E8 de los cinco
campos de s es par bajo k
(mismo cálculo de fase
toral/exteriores que en t).
Después del primer corte, el
twist fusionado hereda el
carácter de C_s y F_i; los
cuatro twist resultantes
multiplican +1. Ahora el
coeficiente de la segunda
fusión **incluye** el oscilador
H y su transformación.
La equivariancia bajo intercambio
relaciona los productos completos
de los coeficientes de costura
para ±Q con **igual** signo
(las fases de la métrica del
intermedio se cancelan).
Así sus contribuciones
no se cancelan. No se impone
a mano que el periodo s
sea un gradiente impar de theta:
la dirección resulta de los
dos pasos de costura local.
Nuevamente, la dirección
está fijada aunque se deje
abierta la cuestión de una
cancelación orbitada; no
sería lícito introducir una
dirección adicional arbitraria.

## 4. Consecuencia para los perfiles W5

Para ambos t,s, se tienen
P(0) proporcional a H·α0,
P(1) a H·α1 y coeficiente
de x a H·α∞. Escribiendo
los tres escalares como
c0,c1,c∞, la identidad afín
da

    c0 α0 + c∞ α∞ = c1 α1.

Las direcciones son
independientes en sus
dos extremos y α1=α0+α∞,
de manera que
c0=c∞=c1 **exactamente**,
o todos cero. El argumento
de costura y paridad anterior
da que en la realización
estándar este escalar común
no es cero. Aunque no se
aceptara todavía ese último
paso por una objeción sobre
el producto físico, los
perfiles no nulos quedan
**unívocamente** fijados, sin
necesidad de la identificación
de la traza afín de género uno.
No se supone que los
escalares t/s sean iguales.

Con P=H_k−H_b+x(H_b−H_a) y
los polinomios derechos
1+ωx,1+ω²x de #687, el
emparejamiento con su conjugado
mediante el Gram positivo
I [[1,1/2],[1/2,1]] de #683
da los tres coeficientes
normalizados (1,ω,ω²) y
(1,ω²,ω), respectivamente.
El cuadrado del primer
coeficiente, en unidades de
I y el escalar común, es
3/4; ninguno se anula.
La integral es finita en
sus cortes y no contiene
intercambios físicos sin
masa en los diez canales
considerados. Se usa la
misma extracción de
superpotencial por dos
fermiones y PCO físicos
de las notas anteriores.
No se determina el valor
absoluto del escalar común
ni su razón t/s, y no
se discute aquí una
eventual definición distinta
de los contactos de cuerda.
La simetría S3 levantada
en la nota anterior hace
comunes las normalizaciones
relativas entre las seis
ternas; el valor no nulo
de la razón se absorbe
en la estrella de #690.

**Siguiente comprobación independiente
recomendada:** cotejar la demostración
de paridad y costura local con la
construcción directa de intertwiners
permutación+shift y, como control de
normalización/torsión, con la traza
theta de género uno. No se usa
esa traza para fijar los perfiles
por sí mismos.

## Reproducción y referencias

`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_cut_profiles.py`. Reconstruye
el espectro completo y verifica las 36
cadenas de cortes, sus cáscaras,
pesos, equivalencia de cosets y fases
locales, la fase toral temporal
y el núcleo unidimensional de la
relación entre las tres direcciones.
Comprueba el emparejamiento cúbico
exacto. Los Ward y la no anulación
de costura son argumentos físicos
de la teoría libre de semilla
con cubiertas, no un cálculo
numérico de la integral.

Para la construcción local de
sectores de permutación con shift,
Barron–Dong–Mason,
[math/9803118](https://arxiv.org/abs/math/9803118),
§3, §7. Para la reducción de
correladores de twists a cubiertas,
Lunin–Mathur
[hep-th/0006196](https://arxiv.org/abs/hep-th/0006196);
para operadores excitados y
no twist,
[arXiv:1211.6689](https://arxiv.org/abs/1211.6689).
Se usa aquí en género cero
la equivalencia de coordenadas
locales y el Ward libre, no la
afirmación más fuerte de que
la traza de género uno de un
orbifold quiral afín tenga
exactamente un determinado
normalizador de la teoría
no quiral.
