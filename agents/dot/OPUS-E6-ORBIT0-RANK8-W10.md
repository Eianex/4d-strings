# En las dos direcciones de rango ocho, W10 se anula exactamente

22-XII-2026 · Complemento al [certificado de rango ocho](OPUS-E6-ORBIT0-RANK8-CERT.md).
Las dos direcciones D-canónicas pasan **F de materia física
hasta grado 11**, sin correcciones de VEVs. Las fuerzas
potenciales de W8 y W10 se anulan por identidades de
correlador, no por una aproximación de coeficientes o
por una integral con polos. No se afirma todavía
planitud a todo orden: W12 sigue abierto.

## Todas las fuentes hasta W11, sin corte de la red

Se usa la lista exacta de tres tipos de fuente F
completables en la red aumentada (mi0,45,46).
La resolución afín Xn=-q enumera toda solución entera
no negativa con suma de n≤10; verificar simultáneamente
sector, R3,R6 da:
- en ambos soportes W8 (28,32,35,45,53,53,53,54),
  W10 (28,32,35,45,53,53,53,54,54,54);
- en el primer soporte, además W10
  (10,11,29,30,31,32,32,34,46,53), fuente mi46.

No hay otra condición de materia hasta W11.
El único W8 ya se conocía cero por la traza de
un adjunto débil; a continuación se obtiene una
identidad más potente estrictamente de cuerda.

## Identidad de seis direcciones de corriente

Consideremos los tres θ1 de mi28,32,35 sin PC,
la pierna cargada θ³ mi45 y n inserciones θ³
de adjuntos (53/54) o singlete47. Todos estos
últimos tienen las mismas etiquetas derechas:
el argumento derecho sirve también si se
distinguen sus componentes izquierdas. Los
tres θ1 tienen A2 distintas de suma cero y
momentos D4 idénticos. No se permite ningún
PC de A2 (H2 total ya es -1).

En las coordenadas combinadas (D4,H), las seis
opciones locales de cada adjunto son exactamente
±e_i (i=0,1,2), con e_i·e_j=2δ_ij.
Sus productos con cada θ1 son respectivamente
+1/2 y -1/2. Las cinco opciones de mi45 se
reducen por conservación exacta a tres:
una por eje especial j. Para ella el objetivo
total de momento D4 y H menos esa opción
tiene coordenadas -1 en los otros dos ejes y
0 en el eje especial.
Los coeficientes y Gram se comprueban
directamente con aritmética algebraica.

Así cada distribución de PC válida consta de
dos vectores -e_i en los ejes no especiales y
k_i pares adicionales +e_i,-e_i en los tres
ejes, con

    n=2+2(k0+k1+k2),    k_i≥0.

La permutación cíclica de ejes reproduce
el mismo **Gram de exponentes en todas las
posiciones**, transportando también la elección
de mi45. No es una permutación que dependa
del resultado de la integral.
Los coeficientes de los productos base
(n=2) de las tres elecciones de mi45 son
iguales y no nulos. Cada par adicional
tiene momento total cero, por lo que su
cociclo cruzado con los vértices precedentes
se anula. Los seis tipos de adjunto en
picture0 conmutan al intercambiar posiciones
adyacentes en la convención de Klein: el
programa verifica las 36 fases y los exponentes
pares. Podemos agrupar los pares sin fase
adicional.

El peso relativo de un par en los tres ejes es,
salvo constante común no nula,

    (1,ω,ω²),    ω=exp(2πi/3),

o su conjugada. Esto se calcula con el
supercorriente SO8, ambos signos y
orientaciones de base. Una permutación
cíclica multiplica el coeficiente por
ω^(k0+k1+k2) (o su conjugada).
Como la elección de mi45 cambia, las órbitas
tienen tres elementos y su suma es cero si
k0+k1+k2 no es múltiplo de 3. Concluimos:

**Para toda esta familia derecha, W_(4+n)
es cero punto a punto cuando n≡0 o 4
(módulo6).** W8 tiene n=4 y W10 n=6,
luego ambas fuentes mi45 se anulan antes
de integrar. En n=8 (W12) esa identidad no
da cero; no se ha calculado su integral.

## La fuente mi46 adicional del primer soporte

El orden de piernas se fija como
(29,30,31,32,32,34,46,53,10,11).
Se seleccionan las primeras tres como no-PC
y se enumeran las 96 asignaciones restantes
compatibles con momento y H. Para cada par,
la menor potencia derecha de cualesquiera
de esas asignaciones fija la congruencia
modular de la potencia izquierda por localidad.
En el bloque izquierdo, con los pesos exactos
de los VEV de la primera dirección, los cortes
de pares se acotan mediante los momentos
anti de K* para los cortes pares y el
peso del giro 1/2 para los impares.
Tras extraer todas las potencias mínimas,
el multigrado residual conforme es

    (-1,0,2,2,2,2,1,0,0,0).

El primer grado es negativo: no existe
un polinomio holomorfo con esa covariancia
y sin polos, luego el bloque izquierdo
es identicamente cero. Esta vez no se
requiere sumar ni una fase derecha.
Se usan todas las 256 clases de K*, con
el censo de 2401 momentos de norma≤2
para fijar los suelos. No hay intercambio
singular que pueda rescatar un bloque
idénticamente nulo.

Por tanto **ambos soportes rango8 tienen
F de materia física a grado≤11**, aunque la
red de completaciones no los protege a todo
orden. No se necesita un jet hasta este orden,
y permanecen los resultados anteriores de
D canónica, grupo residual y Yukawas líderes.
No se afirma F de moduli, planitud D cuántica,
ni selección del vacío.

Reproducir con el checkout High 94bcbb8 de lectura:

    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
      python agents/dot/scripts/opus_e6_orbit0_rank8_W10.py
