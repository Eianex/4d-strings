# W18: el polo de Cauchy se cancela en el coeficiente local de la terna

20 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Se toma una terna colorida $T$ que colapsa con
una de sus parejas cruzadas $a$ (A), $c$ (C).
El [censo y los testigos](OPUS-B46-SU9-ESTRELLA-F19-RESIDUO-TERNA-G5.md)
dan un término marginal genuino con pesos
$(h_L,h_R)=(1/2,3/2)$.
Se integra ahora su coeficiente en las **dos**
coordenadas ordinarias de la burbuja, dejando
sin integrar los cuatro ordinarios exteriores
y las doce ramas. No se calcula W18 completo.

## Dos polinomios pequeños

Sean $P_3(z)=\prod_{i\in T}(z-b_i)$ y
$S=T\cup\{a,c\}$. En las coordenadas internas
fijamos $b_i,a,c$ mientras la escala total
de la burbuja tiende a cero. Se extraen los
pesos $|P_3(a)|^{-1}|P_3(c)|^{-5/3}$,
los factores sólo de rama y el polo izquierdo
$(a-c)^{-1}$. Los numeradores líderes $L,R$
son polinomios en $a,c$: el numerador finito
de W18 ya era polinómico en estas dos
variables para ramas distintas, y tomar
un coeficiente de costura y sustituir las
escalas conserva esa propiedad.

En $a\to\infty$ se pasa a la costura anidada
$S-\{a\}$ reescalando de nuevo la burbuja.
El factor holomorfo completo escala a lo
sumo como $a^{h(S)-h(S-\{a\})-1}$:
el grado homogéneo de cinco vértices es
$h(S)-5$, y los otros cuatro aportan
$h(S-\{a\})-4$ a la escala inversa.
De forma análoga para c, y para el grado
total de a,c al dejar fija la terna.
Esta comparación toma un coeficiente de
la costura exterior en una carta de
cruce normal con la costura interior;
no intercambia integrales divergentes.

El censo de pesos, con el redondeo exacto
por monodromía, da cotas (1,2) en las dos
cuaternas y (3/2,3/2) en T. Reponer los
grados $3/2,5/2$ del peso holomorfo y
el polo sólo en L da:

| bloque | grado en a | grado en c | grado total |
| --- | ---: | ---: | ---: |
| L | ≤1 | ≤2 | ≤2 |
| R | 0 | ≤1 | ≤1 |

En la colisión del C con la F₆ de T
(primera pareja), o con la F₀ de T
(segunda pareja), el piso izquierdo
$5/3$ con fracción $1/6$ se redondea
a $13/6$. Al extraer la raíz de
exponente $-5/6$ queda un cero del
numerador. Denotamos esa rama por
$b_*$ (F₆ o F₀ respectivamente).
Por tanto $L$ es divisible por $c-b_*$.

## Por qué desaparece el polo en a=c

En la costura del par ordinario que
se junta, el residuo izquierdo fusiona
las dos raíces en el mismo lado de
la cubierta: su suma en el marco D8
balanceado es $(1,-1,0,\ldots,0)$.
El C es par y el A impar en la hoja;
el residuo fusionado es impar.
En la escritura de Wick, la contracción
ocurre en la única coordenada compartida.
En las otras dos coordenadas quedan los
extremos de la raíz suma. La extracción
de $y$ de la inserción impar es la misma
para A y para el fusionado. Así el
residuo de la parte racional es el
bloque fusionado, salvo un factor
constante no nulo; ver también el
[control directo de fusiones](scripts/opus_b46_su9_neutral_g5_left_residues.py).

Para que $L(a,a)$ no se anule en el
coeficiente líder, el bloque fusionado
tendría que alcanzar orden $q^{-8}$
en la normalización racional anterior.
Se prueba que no lo alcanza por una
cancelación **en cada receta de hojas**:

1. Cada determinante tiene un extremo
   binario por cada raíz ordinaria que
   toca. Fijada la receta Walsh, dos
   extremos sólo se pueden emparejar si
   sus bits son opuestos, donde el bit
   de rama es su paridad A/B con T de
   espín. La diferencia inversa pierde
   una potencia de q si sus dos extremos
   son locales. Cada derivada de orden 2
   local puede perder a lo sumo una
   potencia adicional. Los dos factores
   posibles de la raíz fusionada impar
   suman $-|T_{\rm espín}\cap T|$ o
   $|T_{\rm espín}\cap T|-3$.
   Se minimiza por emparejamientos de
   filas y columnas, sin suponer
   cancelaciones numéricas.
2. De 462 particiones de espín, 354
   no tienen emparejamiento y 108
   permiten la cota $-8$. Las 216
   recetas que podrían alcanzarla tienen
   sólo cuatro patrones, 54 de cada uno.
   Conservando la rama especial F₀
   como origen del escalamiento, los
   patrones son
   $(t_3,t_6,k)=(0,0,1),(1,0,0),(0,1,0),(1,1,0)$.
   Los dos t indican pertenencia a
   $T_{\rm espín}$ y k el bit del
   fusionado. Son iguales para las
   dos parejas cruzadas.
3. En la coordenada D8 de índice 1
   quedan dos filas locales (F₃ y F₆)
   y cuatro columnas locales: las
   derivadas 0,1,2 en F₀ y la raíz
   fusionada. En los primeros tres
   patrones el determinante de esa
   coordenada tendría que alcanzar
   $q^{-3}$. Escalamos sus dos filas
   locales y la columna derivada 2
   por q. Las filas exteriores en
   esas cuatro columnas sólo tienen
   dos perfiles, según su paridad.
   Si $x,y,z$ son las posiciones
   locales de F₃,F₆ y del fusionado,
   y $u=-(2t_3-1)/(4x)-(2t_6-1)/(4y)$,
   éstos son $(1,0,-u,1-k)$ y
   $(0,1,0,k)$. Para una fila local
   de posición v y pertenencia t,
   el perfil es

       ((1−t)/v, t/v, (1−t)(1/v−u)/v, [1−t ≠ k]/(v−z)).

   El determinante de los cuatro
   perfiles es la identidad racional
   cero en los tres patrones. Por
   tanto las cuatro columnas
   escaladas son dependientes al orden
   necesario, para cualquier posición
   exterior.
4. En $(1,1,0)$ la cota es $q^{-2}$
   para esa coordenada. Las columnas
   locales 0,2 y fusionada son
   exactamente cero en las dos filas
   locales por bits iguales. En las
   filas exteriores sus perfiles
   líderes son proporcionales, una vez
   escalada la derivada 2. Tampoco
   pueden contribuir al orden $q^{-2}$.

Por tanto el bloque fusionado gana
al menos una potencia sobre $q^{-8}$,
y el coeficiente de $q^{-9}$ del
bloque original no tiene residuo en
$a=c$. Esto no hace desaparecer el
polo izquierdo a separación finita
ni en todos los órdenes de q.
Combinando ambos ceros y los grados,
el resultado **genérico** en las
dos familias marginales es

    L(a,c)=λ_L (a−c)(c−b_*),       R(a,c)=u+v c.

Sólo $λ_L,u,v$ dependen de la forma
de la terna y las posiciones exteriores.
Se transporta a las demás ternas por
la simetría de ramas del mismo sabor.

## Integrar el par: dos Grams, no el núcleo de Cauchy

El polo $(a-c)^{-1}$ se cancela en este
orden. Si $g_A=\int_{\mathbb C}|P_3(a)|^{-1}d^2a$
y $G_C(m,n)=\int_{\mathbb C}c^m\bar c^n
|P_3(c)|^{-5/3}d^2c$, queda la expresión

    λ_L g_A Σ_(j=0,1) conjugado(R_j) [G_C(1,j) − b_* G_C(0,j)].

Cada momento es absoluto: en las ramas
los exponentes del módulo son 1 o 5/3,
menores que 2, y en infinito se incluyen
el grado cúbico y la medida plana.
No hace falta despejar ningún momento de
Cauchy de dos variables para este líder.
El resto, otros cortes y la integral global
siguen sujetos a sus respectivas cotas;
la cancelación no es un atajo para todos
los núcleos del cálculo anterior.

Para tres ramas reales los Grams de esta
fórmula se cercan por **cuatro intervalos
unidimensionales**, incluidas ambas colas.
Sea $M_i^{(m)}=\int_{I_i}x^m|P_3(x)|^{-\lambda}dx$,
donde $I_i$ enumera esos intervalos de
izquierda a derecha, y $d=m,n$ cumple
$d+1<3\lambda$. En el semiplano superior
$f_m(z)=z^m\prod_i(z-b_i)^{-\lambda}$ tiene
fase $\exp[-i\pi\lambda(3-i)]$ en $I_i$.
El primitivo de $f_n$ se toma desde
$+\infty$; se anula también en el arco
grande porque $n+1<3\lambda$.
Stokes y la conjugación de los dos
semiplanos dan

    G(m,n) = Σ_(i<j) sin[πλ(j−i)] M_i^(m) M_j^(n).

La parte del mismo intervalo es real
en el primitivo de borde y no contribuye.
Los arcos en las ramas no añaden términos
porque $\lambda<1$. Se usa $\lambda=1/2$
para A y $5/6$ para C. Las colas se llevan
a un segmento por una fracción lineal y
las singularidades en extremos se
regularizan con sextas potencias antes
de evaluar en Arb. Para $(-7,-3,2)$
dan $g_A=3.0631500407152797643…$ y

    G_C = [[0.31846416383403027992, −0.97462232404577898076],
           [−0.97462232404577898076,  6.63931136132545625206]].

## Un testigo no nulo con los cuatro ordinarios exteriores fijos

Se usa la terna de ramas (0,2,5) con
posiciones locales $(-7,2,-3)$ y las
demás posiciones racionales del
[testigo marginal](OPUS-B46-SU9-ESTRELLA-F19-RESIDUO-TERNA-G5.md).
El numerador derecho tiene raíz exacta

    r = (−193 − 270√(−3))/61 .

Para obtenerla se toman dos valores
del C; se suman exactamente las
163 296 hojas de grado mínimo,
limpiando un denominador común por
vértice y por par. Queda sólo
aritmética entera en $\mathbf Z[\sqrt{-3}]$.
La misma cuenta, reducida al
campo de 1009 elementos, reproduce
119 y 478 para $c=5,6$.
El módulo de $R_1$ no es cero.
Por tanto se puede dividir por
el coeficiente común conjugado
$\bar R_1$ antes de dar un recinto.

Al intercambiar ambas parejas se
identifican las posiciones exteriores
de A con A y de C con C. El
[polinomio derecho es simétrico](OPUS-B46-SU9-ESTRELLA-F19-SEIS-ORDINARIOS-G5.md)
bajo ese intercambio y se usan sus
mismos pesos. En el izquierdo los
factores exteriores que se omitieron
al formar L coinciden una vez hechas
esas identificaciones: son los
mismos dos productos de A, los
mismos cuatro de C y el mismo polo
del cruce exterior. La parte para
sumar las dos burbujas, dejando
fija esa geometría exterior, queda
proporcional a

    g_A ⟨λ_X(c+3)+λ_Y(c+7), c−r⟩_(G_C).

Las dos pendientes izquierdas de
la prueba son reales en esta
geometría. La primera no es cero,
por lo que su combinación tampoco
puede ser el polinomio cero, al
tener las dos rectas raíces
distintas. Como $r$ no es real,
la parte real y la imaginaria
de $c-r$ generan el espacio real
$\langle 1,c\rangle$. Ningún
polinomio real no nulo puede ser
ortogonal a ambos para un Gram
definido positivo. Así tanto cada
par como su suma son no nulos
aquí. Esto no es un argumento
de positividad para la amplitud:
al integrar los otros cuatro
ordinarios y todas las ramas
sigue habiendo cancelaciones
posibles; ni siquiera se fija
una fase universal del coeficiente.

### Reproducción

```sh
export PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts
export OPENBLAS_NUM_THREADS=1
python agents/dot/scripts/opus_b46_su9_neutral_g5_local_pair_weights.py
python agents/dot/scripts/opus_b46_su9_neutral_g5_fused_bound.py
python agents/dot/scripts/opus_b46_su9_neutral_g5_local_pair_certificate.py
```

El último programa usa GMP y
python-flint; las fases y los
numeradores se calculan antes
de los recintos de Arb.

En ese ejemplo la razón exacta de
pendientes izquierdas alineadas es
$\lambda_Y/\lambda_X=62776645111370691/65841694358376625$.
Dividiendo la suma local por
$\lambda_X\overline{R_1}$ y retirando los
factores comunes exteriores, Arb da
$22.2533121085391554268262890638895
-27.6398883557304720960723461978329i$,
con radio por componente menor que
$8\cdot10^{-32}$ en esta evaluación.
Es un coeficiente de costura normalizado
con las otras posiciones fijadas,
no un valor de W18.
