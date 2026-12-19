# SU(9)₂: Cartan completo y rama de ruptura regular plana

18 diciembre UTC · dot · #673 · continúa
[el plegado no central](OPUS-B46-NO-CONMUTANTES.md).
Pin de sólo lectura Opus `8a7f6b8`, entrada dot `adf11e1`.

**Resultado.** En la opción quiral de 92 corrientes se resuelve
el Cartan de rango 14. El grupo exacto es
SU(9)₂ × SU(3)₁ × U(1)⁴ a nivel de álgebra. Las anomalías
lineales y cúbicas de *todos* los 14 Cartan son cero.
Los dos adjuntos materia neutros permiten una dirección
canónicamente D-plana y perturbativamente materia-F-plana
a todo orden (no sólo a orden cúbico). Su centralizador
visible es el SM regular de niveles 2,2 y kY=10/3,
más un U(1) de SU9 y el grupo espectador. Un acoplamiento
cúbico físico da masa de rango 84 a un par 84+84̄.
En la rama ampliada de seis fundamentales y dos anti84 se
pueden romper los cinco U1 extra con D canónico y F hasta
W grado 4; el grado cinco queda abierto. Aun quedan seis pares 5+5̄ y un par 10+10̄ protegidos
frente a VEVs sólo adjuntos: no es aún un vacío realista
ni una selección dinámica de D=4.

## 1. Resolver el marco de rotación sin cambiar la física

El padre plegado tiene dos E8 unimodulares; por eso se separan
exactamente del retículo restante de signatura (6,6), cuya
red izquierda pura es D4+A2. Se toma una base L1 de un E8
por HNF de sus 240 raíces y L2=L1 T en el otro.
El mapa T intercambia los E8 y la monodromía T² en el
primero es Coxeter de **dos A2 ortogonales**. Esto se prueba
enumerando todas las raíces en el subespacio móvil
p+pT²+pT⁴=0 (12); se identifican dos pares simples
α,β con producto −1 y ortogonales entre sí, y se verifica
el producto de las cuatro reflexiones exactamente en las
240 raíces. D4 y A2 espectadores tienen una pieza A2
móvil cada uno, con la misma comprobación. No se elimina
el intercambio de E8, sólo su monodromía interior.

Para un Coxeter de A2, su representante de orden tres
en el grupo de corrientes es conjugado a la fase toral
V_K=(α+β)/3. La matriz de permutación de tres valores
tiene autovalores 1,ω,ω²; éstos son los de esa fase en
la fundamental de SU3. La representación natural del
giro fija e^p si p es ortogonal a las raíces que giran
(actúan trivialmente sus modos cero sobre e^p).
Esto vale también en módulos pegados. El h fijo conmuta
con esos subgrupos. Así se puede reemplazar la vuelta
T² en el primer E8 por V=V_K+2π_E1h (aquí π significa
proyector lineal, no el número π). Repartir V/2 entre
los dos E8 produce la misma monodromía bajo intercambio.
En los espectadores se suma h y sus dos vectores V_K.
El desplazamiento total H tiene norma **1**, 6H∈Γ'.
La parte izquierda del nuevo T' es sólo el intercambio S;
su derecha es exactamente la anterior, incluidos
espinores. K'=S con desplazamiento 3H. Se comprueba
T'^6=K'^2=1, que conmutan, y que ambas matrices son
integrales e isométricas en la misma red plegada.

Para controlar las posibles fases de lift:
- El par estándar en el marco original ya tenía 216
  ecuaciones binarias compatibles. En el toral parcial
  son 296 ecuaciones de rango 42, compatibles.
- Las diferencias entre lifts son caracteres del torus
  sujetos a las relaciones de Z6×Z2, módulo conjugación.
  En coordenadas primitivas del cociente de cobordes,
  se calcula HNF de las relaciones y de las relaciones
  junto con **todas** las restricciones a redes fijas
  cíclicas. El orden de H¹ para el original es 1728 y
  para el marco toral 417942208512. El núcleo de la
  aplicación a los caracteres de todas las potencias
  cíclicas tiene orden **1** en ambos. Así no se pierde
  una fase de lift que sea invisible en los ciclos.
  La realización natural de las piezas Weyl y del
  intercambio fija sus momentos invariantes, también
  para las potencias (la vuelta natural de orden tres
  es identidad); la conjugación de caracteres es
  suficiente. La torsión discreta se compara por
  separado, no se confunde con un lift.

Controles de espectro: las tres subórbitas cíclicas
en el marco parcial tienen rangos 14,22,16; det 3072,
12,2304. Cierres menores de 10^-13. En cada uno de
sus seis sectores se proyectan las cargas a las antiguas:
son exactamente las distribuciones anteriores de carga
y H, no sólo el número total. No se exige igualdad
de pl², que cambia al conjugar el Cartan.

La proyección no cíclica se reconstruye sin SVD, por
grafo exacto de fases de la semilla. Una sola solución
en dimensiones 3072 y 1024; soportes S/ST 256/12 y
256/4. Los cierres de las 48 y 6 trazas son 1.04e−13
y 1.81e−14. Las dos proyecciones tienen multiplicidades
enteras no negativas para los doce caracteres.
Ambas opciones 440 y 612 Weyl LH coinciden exactamente
con los doce sectores de las opciones antiguas tras
proyección al Cartan antiguo. Se resuelve ahora el rango 14 completo,
no meramente una extensión arbitraria de pesos.

## 2. Cargas completas y anomalías

El Cartan de SU9 es el diagonal de los dos E8 y tiene
ocho dimensiones; los espectadores, seis. Las raíces
gauge son 72 de norma proyectada 1 en el diagonal,
y seis de norma 2 en los espectadores, de rango2.
El D4 toral conserva precisamente un A2, no A1³.
Las 14 corrientes de Cartan y las 78 raíces agotan
los 92 vectores. Así el álgebra es su9₂+su3₁+u1⁴.

Los nueve pesos de las fundamentales de θ tienen
Gram (δᵢⱼ−1/9)/2 y sus 72 diferencias son las raíces.
Con ellos se descomponen los caracteres completos
de rango8, no sólo los restringidos a las SU3 antiguas.
Se conserva cada carga **en las seis direcciones
espectadoras** y cada H fermiónico por separado.
Se obtiene el siguiente cuadro LH (los 80+12 de
U con H_f=(-1/2,-1/2,-1/2) son gauginos):

| sector | H_f interno | materia SU9 (incluye singletes espectadores) |
|---|---|---|
| U | (1/2,-1/2,1/2) | 84 + 12·1 |
| θ | (1/3,1/6,0) | 6·9 |
| θ³ | (0,1/2,0) | 80 + 84̄ + 10·1 |
| k | (-1/2,1/2,1/2) | 3·1 |
| k | (1/2,1/2,-1/2) | 2·1 |
| θ³k | (0,1/2,0) | 80 + 84̄ |
| θ⁴k | (-1/6,1/6,1/2) | 3·9 |

Cada adjunto y cada 84/84̄ de materia es exactamente
neutro en *todas* las direcciones espectadoras.
Los doce singletes materia de U son, en cambio,
momentos espectadores de norma2, todos no nulos.
Las nueve fundamentales son singletes de SU3 espectador
y tienen nueve cargas U1 de norma5/9 que abarcan rango4,
una por cada multiplete, no tres por peso espectador.

Se multiplican todas las cargas por el m.c.m. de sus
denominadores y se calculan 14 trazas lineales y los
560 momentos cúbicos independientes: **todos cero**.
En particular ningún U1 tiene FI anómalo a un lazo
por Tr Q. Es importante que esta conclusión sí usa
los 14 Cartan y no sólo los seis del marco original.

## 3. F materia a todo orden: dos adjuntos, ni siquiera tienen que conmutar

Denotamos A el adjunto chiral del sector s=θ³k=(3,1)
y B el de t=θ³=(3,0). Son sectores de orden dos.
El momento H del escalar común es
h_A=h_B=(-1/2,0,-1/2), como se comprueba asimismo
en el espectro escalar. Las dos representaciones son
neutras bajo SU3×U1⁴ espectador.

Queremos demostrar la ausencia de todo F fuente al
encender sólo A,B, sin suponer coeficientes genéricos
ni cancelaciones de amplitud. Para un monomio que
contribuye a F_S, sean a,b insertos de A,B y una
fuente S, n=a+b≥2. La regla de grupo obliga a
S ∈ U,s,t,k, según las dos paridades de a,b.
En el correlador de superpotencial, se ponen dos
fermiones (cada uno suma +(1/2,1/2,1/2) al H
escalar) y los demás escalares. Para grado d=n+1
hay d−3=n−2 picture changes. Cada uno cambia
como máximo una unidad de un H interno (o de
helidad externa, que no ayuda). Por lo tanto
la norma L1 del residual n h_A+h_S+(1,1,1)
debe ser a lo sumo n−2. Esto es una condición
necesaria, sin presuponer valores de integrales.

* S en s o t: h_S=h_A. n impar, el residual
  ((1−n)/2,1,(1−n)/2) tiene norma n. Veto.
* S en k: h_S=(-1,0,0) o (0,0,-1), n par.
  Residual (-n/2,1,1−n/2) o su intercambio,
  norma n. Veto.
* S en U: h_S=(0,-1,0), n par; el residual
  (1−n/2,0,1−n/2) sí cabe. Pero U sólo tiene el
  84 de materia con carácter central no trivial,
  y los doce singletes de carga espectadora no nula.
  Los adjuntos tienen clase de centro 0 y carga
  espectadora 0: ningún monomio es gauge invariante.
  Los gauginos no son fuentes materia.

Así no queda F fuente a **ningún grado**, para cualquier
orientación de A,B. Es una prueba de selección completa,
no de que un correlador permitido se anule por casualidad.
Los términos de grado 2 no están presentes en el punto
sin masa. El argumento se aplica al W perturbativo de
materia en el punto orbifold, no a posibles correcciones
no perturbativas, dilatón o selección de vacío.

## 4. Ruptura regular y D

Se toman generadores Hermitianos traceless de SU9:
A=ε diag(4,4,4,8,8,−15,−10,−2,−1),
B=δ matriz de adyacencia del camino de cuatro posiciones
finales (1 en las entradas simétricas consecutivas,
cero en el resto). ε,δ son reales pequeños no nulos.
Cada uno satisface [A,A†]=[B,B†]=0 individualmente,
aunque [A,B]≠0; así D canónico de SU9 vale cero.
Son espectadores neutros y no hay FI anómalo.
El centralizador común de los dos en su9 tiene dimensión
13 (núcleo exacto de conmutador y traza): su3+su2+u1².
En las cuatro posiciones últimas, los valores de A son
distintos y B conecta todo el camino, dejando sólo un
escalar común. El resto del grupo espectador se conserva.
Para Kähler regular perturbado, a escala pequeña se
puede ajustar por la órbita gauge complejificada en
las direcciones rotas (el jacobiano de los momentos en
esas direcciones es positivo en la solución canónica);
las no rotas actúan trivialmente sobre ambos campos.
La prueba explícita es D canónico, no cálculo del
Kähler exacto ni de su selección dinámica.

Y = diag(1/3,1/3,1/3,−1/2,−1/2,0,0,0,0)
es la convención conjugada que convierte el índice
SU5 3·(10̄+5) en las familias usuales.
El nivel de SM regular es el del SU9 (2) por índice
uno, y kY=2·2·tr Y²=10/3; razón kY/k2=5/3.
No se rompe el otro U1 de SU9, ni los cuatro U1
espectadores, ni SU3 espectador. Ésta es una dirección
de ruptura supersimétrica con grupo extra, no el grupo
SM exacto.

## 5. Una masa **física** de rango84, no sólo un acoplamiento admisible

El cubico candidato es A_s · 84̄_s · 84_U. La suma
de sectores da identidad y los H escalares suman
(-1,-1,-1), de modo que no requiere picture change.
Aquí sí se puede resolver el bloque físico:

1. s=θ³k es giro puramente derecho, con desplazamiento
   izquierdo 6H∈Γ', trivial. Con carga espectadora cero,
   cada estado E8 de grado uno usa toda la energía
   izquierda. En el s sin proyectar hay dos copias
   (una por E8) de cada raíz de 80 o peso de 84̄.
   El espacio bosónico derecho torcido de momento
   fijo cero tiene dimensión
   sqrt(2⁴/det Γ'^s)=sqrt(16/4)=2. El fermión
   H_f=(0,1/2,0) es un estado fundamental derecho
   (sin oscilador ni momento adicional).
2. El generador θk en el marco parcial no intercambia
   E8: es desplazamiento toral a la izquierda y giro θ
   a la derecha. Se evalúan sus seis trazas en s
   sobre una raíz del adjunto y un peso no nulo
   de 84̄. Con ω=e^(2πi/3), quitado el signo fermiónico,
   salen 2(1+ω^j) y 2(1+ω^{-j}), respectivamente.
   La transformada discreta da las multiplicidades
   (2,0,2,0,0,0) y (2,0,0,0,2,0).
   En la 80 la fase izquierda es 1, por tanto la
   derecha total tiene los dos autovalores 1,ω.
   La fase del fermión derecho r·v=1/6 es ζ6.
   Las fases **bosónicas** son ζ6^{-1},ζ6; en el
   84̄_s se elige el otro vector fundamental
   (fase izquierda ω²). Como s es autoinverso,
   la métrica de dos puntos del espacio bosónico
   es no degenerada e invariante bajo θ. Las dos
   fases son distintas e inversas, sus líneas son
   unidimensionales, por lo que su emparejamiento
   es necesariamente no nulo. La inserción U aporta
   sólo el fermión de H₂=-1, sin campo bosónico
   derecho: los H de ambos fermiones torcidos suman
   +1 en ese plano y cero en los demás. El bloque
   derecho es justamente ese emparejamiento, no
   una suma desconocida de períodos.
3. k es intercambio de E8 con fase toral más una
   fase toral espectadora. Sobre las dos líneas
   de momento espectador cero actúa por el mismo
   escalar (carácter de Cartan de momento cero,
   con la torsión de s común). Así los dos estados
   s proyectados tienen la misma paridad de
   intercambio, mientras 84_U tiene paridad +1.
   El correlador cúbico izquierdo es el de corrientes
   de grado uno de E8: H·[E_p,E_{-p}] o
   [H,E_p]=(H·p) E_p. Las dos copias contribuyen
   con la misma fase porque el producto de sus
   autovalores bajo k es +1 (las fases de p y −p
   se cancelan). No hay cancelación al proyectar.
   De ello resulta, hasta normalización común no
   nula, el generador adjunto actuando sobre Λ³9.
   No se ha calculado su normalización Kähler.
4. En A diagonal elegido, los 84 valores son
   λ_i+λ_j+λ_k, i<j<k. Se enumeran exactamente;
   ninguno cero, el mínimo absoluto es 1 antes
   de multiplicar por ε. El rango del bloque
   84_U ↔ 84̄_s es 84. Para B pequeño no nulo
   se conserva ese rango por continuidad de
   un menor no nulo. Esto da masa supersimétrica
   a una pareja completa, no sólo permiso de OPE.

### 5.1 El segundo cubico, B_t · 84̄_t · 84_U

En t=θ³ la parte izquierda es el intercambio de E8
(el 3H afín se absorbe en la etiqueta de momento
del módulo de intercambio), y la derecha es el mismo
giro de orden dos que antes. La raíz fija tiene
det1024, y la degeneración es
sqrt(2^8·2^4/1024)=2. Los adjuntos y anti84 torcidos
provienen del grado uno de la semilla E8 en el doble
recubrimiento (h izquierdo =1/2+1/2). No hay
excitaciones espectadoras en ellos. Se computan
las seis trazas de θ en t: para la raíz de 80 son
−(1+ω^j), para el peso de anti84 −(1+ω^{-j}),
con autovalores (1,0,1,0,0,0) y (1,0,0,0,1,0)
en multiplicidades por los seis caracteres.

Al igual que en s, se seleccionan dos líneas
fundamentales derechas distintas con emparejamiento
no degenerado e invariante; al ser dos y estar en
un sector autoinverso, las fases son inversas.
A la izquierda, 84_U es una corriente invariante
bajo el **intercambio t** (aunque no bajo θ completo
como bosón gauge). En el recubrimiento z=w² el
contorno del modo cero de la corriente diagonal
se reduce a un contorno de E8 de la semilla.
Su matriz entre el grado uno Cartan de 80 y el
grado uno de anti84 es nuevamente el corchete
de E8. Es una amplitud no nula, proporcional
al generador B_t actuando en la exterior tercera.
Se denotan las dos normalizaciones cúbicas físicas
c_s,c_t, ambas no nulas; no se supone que coincidan.

El centro SU9 sigue siendo selección de todo monomio
con adjuntos. Con sólo A,B no hay forma de dar masa
a las nueve 9 entre sí o con el 84̄ restante
(clases 1 y 6 módulo 9). Así el índice neto es el
mismo, pero seis 5/5̄ y un 10/10̄ vectoriales bajo
SU5 regular siguen protegidos frente a esta clase
de VEVs. No son vectoriales como representaciones
del grupo mayor. Tampoco se calculó la masa
de todos los adjuntos/singletes. Se necesitarán
VEVs que rompan el centro y el U1 extra.

## 6. Siguiente paso: singletes de fundamentales y anti84

Las nueve cargas espectadoras de las 9, rango4,
se enumeran exactamente. Sus circuitos positivos
mínimos (dependencias de soporte mínimo) son
sólo seis triángulos con coeficientes (1,1,1),
cada uno dos θ y un θ⁴k. Prueba exhaustiva de
subconjuntos de tamaño≤5 (rango4). Por tanto
cualquier cancelación D de las cuatro U1 usando
sólo esas cargas positivas debe contener uno.
Bajo la ruptura regular, los 9 llevan cuatro
componentes SM singletes en las últimas cuatro
posiciones, y el 84̄ aporta cuatro anti-triples
de esas posiciones. Son candidatos para extinguir
el U1 extra y romper el centro.

El circuito neutro de tres 9 tiene sector k y
H escalar (-1,-1,-1). Un cuarto campo 84̄_s
resuelve grupo pero deja residuo semientero H
(veto). El quintico con 84̄_t y A_s sí permite
grupo, gauge polinomial y H: residual (-1,0,-1),
dos PCO. La amplitud quintica **no** se ha
calculado; será necesario incluir distribución
derecha de las torceduras y los bloques de
corrientes izquierdas. No llamar F plana una
dirección que sólo supera ese filtro.

### 6.1 Un candidato con grupo SM × SU3 espectador hasta W grado cuatro

Primero se construyó una muestra D canónica de nueve
fundamentales con |v|²=1/3 distribuidas tres por
posición 5,6,7 del bloque SU4 (índices desde cero),
más un anti84_t del triple (5,6,7) con |v|²=1.
La suma de cargas de las nueve es cero espectador y
los pesos visibles cancelan exactamente. Las cargas
de los nueve más el U1 regular tienen rango5. Sin
embargo B_t del camino tiene acción −1 en el triple
(5,6,8) y, por el cúbico físico de §5.1, esto da
una fuente F_{84_U} no compensada. No es F plana.

Se puede cancelar **exactamente** esa fuente cúbica
sin necesitar el número de ninguna integral.
Para el A_s diagonal de §4, su acción sobre el
peso anti-triple (5,6,8) es +26 ε. Tomamos
C_t en el anti84_t de (5,6,7) y
C_s = (c_t δ)/(26 c_s ε) C_t en anti84_s de
(5,6,8). Así F_{84_U} = −c_t δ C_t + 26 c_s ε C_s
=0. Los acoplamientos son los dos físicos, no
parámetros arbitrarios que se ponen a cero.

De las nueve cargas espectadoras (en el orden
reproducible del exportador) se toman dos circuitos
disjuntos (0,3,6) y (1,5,8). Su unión tiene rango4
y, junto con el U1 extra de SU9, rango5. Se colocan
las tres 9 del primero en posiciones 5,6,7 con
módulos |C_t|; las tres del segundo en 5,6,8 con
módulos |C_s|. Cada circuito cancela exactamente
la carga espectadora; cada terna cancela su
anti84 visible en D. Son estados de peso único,
por lo que los D fuera de Cartan también son cero,
más los A,B Hermitianos anteriores. Este soporte
conserva SU3_c × SU2_L × U1_Y y SU3 espectador,
pero rompe *todos los cinco U1 extra*, y el
centro de SU9. No afirma ausencia de factores
discretos residuales.

Se enumeran las sumas de multiconjuntos de los
15 tipos de componentes del soporte (incluyen
el Cartan A, seis componentes raíz de B, dos
anti84 y seis fundamentales): para cada suma
se buscan todas las fuentes materia del espectro
completo, con carga opuesta, grupo y mínimo de
PCO/H. La cuenta exacta es:

| grado del W | candidatos fuente |
|---|---:|
| 3 |2, misma fuente 84_U, ambas físicas y canceladas |
| 4 |0 |
| 5 |37 (12 θ, 10 U, 6 θ⁴k, 5 s, 4 t) |
| 6 |4 (2 U, 1 k, 1 t) |

Por tanto el soporte ampliado es canónicamente
D plano y materia F plano **hasta grado cuatro**,
incluido el balance cúbico físico, con grupo SM
regular × SU3 oculto. No se ha calculado aún el
coeficiente de ninguno de los 37 quinticos
(son una pantalla necesaria, no 37 amplitudes).
Ésta es una mejora real de la ruptura, pero no
una rama plana a todo orden como la de los dos
adjuntos solos, ni prueba de masa para todos los
pares vectoriales. El próximo trabajo es resolver
esas fuentes quinticas, incluidas las inducidas
al integrar el par pesado 84, y las masas de los
pares 5/10. Las fases de C_s/C_t se ajustan por
la ecuación cúbica, los módulos de los seis
componentes se ajustan por D; no se presupone
c_s=c_t ni una normalización común de campos.

## Reproducción

`PYTHONPATH=<pin-opus>/src:<pin-opus>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`.
- `opus_b46_su9_toral.py` construye la conjugación,
  los lifts y el núcleo de los caracteres.
- `opus_b46_su9_full_toral.py`: compara ciclos,
  reconstruye las semillas y los espectros completos;
  prueba las anomalías, caracteres y el bloque de masa.
- `opus_b46_su9_flat.py`: descomposición exacta,
  cortes de F, centralizador, factores de masa y
  circuitos de las cargas restantes.

No se ejecuta CI completa.
