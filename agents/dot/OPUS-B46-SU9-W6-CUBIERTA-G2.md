# SU(9)₂: las cubiertas W6 no se anulan por paridad del theta

19 diciembre 2026 UTC · dot · sigue #687 y la extensión
[F6, reflexiones](OPUS-B46-SU9-F6-REFLEXIONES.md).
Pin dot `e951f5c64ec183119a11f0b7a63e4b05ee63629c`, Opus `8a7f6b8`.

**Cálculo exacto condicional al trazado afín estándar.** En
la especie t de los dos sexticos fuente S15/S18 hay seis
intercambios E8. La característica de género dos obtenida
por las semillas y medias ramas es impar. 32 raíces de
rango6 fijan sus dos gradientes en el plano de diferencias
de los tres pesos fundamentales. En tres degeneraciones
separantes, la componente que contiene el oscilador
Cartan B es impar con gradiente no nulo; la otra es par
con theta escalar de primer coeficiente ±2. Así no se
puede declarar cero la contribución izquierda por paridad
sin más. En s, los seis residuos C_s+F de ambas fuentes
reducen también a características impares con gradiente
no cero, como #687. No se calcula la integración de bloques
físicos ni la normalización relativa s/t. Hay que controlar
los canales de intercambio reducible B+C (peso izquierdo1),
no aplicar la prueba de integral finita del quintico a W6.

## 1. Característica de género dos

En un término gauge se leen los coeficientes del adjunto
con una Cartan H y los F en tres posiciones distintas,
antes de evaluar el soporte con raíces y posiciones
repetidas. Sea p_i la semilla de los tres F, r=−Σp_i
la del anti84. Sus productos E8 p_i²=8/9,
p_i·p_j=−1/9, r²=2, r·p_i=−2/3 son los de #687.
En t los seis intercambios tienen semillas

    (B_t,C_t,S,F_0,F_1,F_2) = (0,r,0,p_0,p_1,p_2).

El B_t Cartan es un oscilador en la semilla. El S de
sector k o t no tiene semilla E8; su peso izquierdo
restante está en la carga espectadora. Las tres primeras
etiquetas afines b_i son 3, las F son 1 o 7. Así
λ_i=p_i−b_i V∈E8 y Σλ_i∈2E8.

Los seis puntos de ramificación de una curva de género2
son medios períodos (diferencias respecto de uno de ellos);
para la formulación estándar véase, por ejemplo, arXiv:1312.0445,
sección 1. Uso B_t como base 0 del Abel. Las cinco
clases binarias no nulas h_i se pueden escoger como

    e1, f1, e1+f1+e2, e1+f1+f2, e1+f1+e2+f2,

con <e_i,f_j>=δ_ij y las otras parejas de base cero.
Su suma es cero; todas las parejas distintas tienen
producto simpléctico1. En el ansatz de trazado afín
estándar de #683 (ahora en dos asas), la contribución
semilla y los desplazamientos de ciclo completan las
cuatro medias características (a1,a2,b1,b2) a
Σ_i λ_i h_i/2 módulo E8. Esto generaliza la fórmula
comprobada para los cortes de género uno; la identificación
con los intertwiners ORBIFOLD-sumados en género dos
**sigue siendo una condición**, no se deduce sólo del
espectro ni de la lista de medios períodos.

La característica E8 es impar si
4 Σ_I a_I·b_I es impar. Por la propiedad simpléctica
de las h_i y la paridad de E8, esta paridad es
Σ_i λ_i²/2 mod2 (invariante bajo escoger otra base o
permutar las ramas). Los λ de B y S son iguales;
se cancelan en la suma. Queda la misma paridad impar
de la cubierta de cuatro intercambios t de #683.
Se comprueba directamente en las dos fuentes y en
una base simpléctica explícita. El theta escalar de
argumento cero se anula; la corriente Cartan de genuino
trazado afín deja la derivada de período, no el término
de formas primas multiplicado por theta escalar cero.

Para cada raíz γ de E8 que tiene producto par con
los cuatro 2a_I,2b_I, su reflexión fija ambos cosets
y sus caracteres sin fase (cada a_I·γ,b_I·γ es entero).
En los dos casos hay 32 raíces de esta clase, rango6.
Las dos diferencias p_0−p_1 y p_0−p_2 son ortogonales
a todas ellas y generan el complemento fijo de rango2.
Por eso ambos gradientes del theta de género2 están
en ese plano, sin necesidad de truncar una serie
de Siegel. No implica que el gradiente sea no nulo
en todo punto ni fija el valor de la integral.

## 2. Degeneraciones separantes: tres con B en asa impar

En la degeneración de una cubierta de seis ramas a
dos toros hay tres ramas externas por componente y
un nodo de intercambio. Para un triple I de ramas
el label λ del nodo es Σ_{i∈I} λ_i módulo 2E8,
y la paridad del theta de esa asa es
Σ_{i<j∈I} λ_i·λ_j módulo2. Comprobamos los diez
repartos posibles poniendo B en una de las asas.
Siete tienen la asa de B par, la complementaria impar;
**exactamente tres** tienen B impar: B y dos F.
Las otras ramas son C,S y la F restante.

En cada una de esas tres degeneraciones se eligen
ciclos del asa impar con la clase a del par F_i,F_j
(raíz α=p_i−p_j dividida por2) y b del par B,F_i
(clase isótropa). Se verifica 4a·b impar. Sus dos
momentos mínimos Q=±α/2 dan theta escalar cero y
gradiente con fase imaginaria no cero, a lo largo
de α como en #687. La otra asa, C,S,F_k, tiene
media raíz r/2 para a y para b la media raíz α/2
ortogonal a r. Su peso mínimo Q²=1/2 da dos fases
reales iguales: theta escalar líder +2 o −2; no es
idénticamente cero. El producto de los dos períodos
es no nulo en esa degeneración (para H·α≠0), en
el trazado estándar. El oscilador B está en la asa
impar, cuya 1-forma en el punto ramificado no es cero.
Las seis pruebas se hacen con los momentos exactos
(3 repartos por fuente), no se elige la paridad de
cada asa de manera separada.

La cota de peso izquierdo intermedio de B+F_i+F_j
(es intercambio impar) es 1/2+|p_i+p_j|²/4 más la
mitad de la norma espectadora sumada; da 5/3 para
la pareja de sabores repetidos del soporte y 7/6
para las otras dos. Ninguna de estas separaciones
puede llevar una partícula física de masa cero en
el corte izquierdo. No se confunde que el término
líder separante sea no nulo con una amplitud no
reducible integrada no nula.

## 3. Otros cortes y especie s

Se enumeran las 15 cáscaras de dos intercambios
de la especie t para cada fuente. B+C tiene mínimo
h_L=1, B+S tiene h_L=1/2 de sólo carga; en este último
el oscilador Cartan B no puede fusionar a las dos
vacantes E8 sin un operador de corriente (un único
heisenberg entre vacíos tiene coeficiente cero en la
cubierta local estándar). El mínimo h_L=1/2 no es
por tanto un polo físico demostrado. Los otros trece
pares tienen h_L>1 (7/6,3/2,5/3 o 2). En B+C sí
existe cúbico físico X_U de #677; hay que estudiar
la factorización complementaria y cualquier sustracción
de intercambio de masa cero al extraer W6, además de
los cortes múltiples. La misma precaución para A_s+C_s
en la especie s: cúbico X_U físico, no presumimos
que la integral de W6 sea la de W5.

En s hay cuatro intercambios E8 (S y las tres F),
C_s ordinario de raíz r y A_s corriente impar.
C_s+F_i da la semilla p_i+r, etiqueta a_i+6 y peso
7/6. Los cuatro intercambios restantes son S, esa
fusionada y las otras dos F; S tiene λ=−3V, como
B_t en la costura de #687, pero aquí sin oscilador.
La característica es la de aquella costura, impar,
y su gradiente va por la diferencia de los otros dos
pesos. Las seis pruebas (3 por fuente) tienen una
media raíz mínima ±α/2 con fases opuestas y gradiente
no idénticamente cero. A_s impar en la cubierta ve
ese período, condicional a la identificación física.

**Próximo paso:** determinar normalizaciones de los
intertwiners físicos, seguir las fases y factores de
costura de género1 y género2, y resolver la suma de
imágenes PCO/factorización del sextico. La comparación
física de las dos amplitudes en #687 sigue abierta;
no se ha establecido cancelación ni no cancelación
de las dos F6. Tampoco se selecciona un vacío ni se
atribuye a este cálculo la derivación de D=4.

Reproducción: `opus_b46_su9_w6_cover2.py`, con el mismo
`PYTHONPATH` y `rebuild(with_shift=True)` de #687; pruebas
de 30 cáscaras, 20 paridades separantes, 6 límites no
nulos del theta de género2, y 6 residuos de género1.
Sin CI completa local. La parte de theta y retículos es
exacta; la identificación del trazado y la amplitud
física continúan condicionales.
