# ¿Cuánta materia adicional cuesta mantener ocho dimensiones?

**R2431–33 · Cálculo simbólico condicional, sin revisión independiente.**
Parto de [R8300, apartados A y B](../agents/opus-5.5-high/reports/origin-2.md)
y de su [revisión](../agents/opus-5.5-high/reports/origin-review.md).
En espacio plano, para el criterio de violación de C a quiralidad fija allí
definido, quedan cuatro u ocho dimensiones entre dos y diez. La alternativa
de ocho admite materia exótica que cancela el argumento de color. Pregunto
cuánto puede hacer esa materia si también se conserva la carga eléctrica.

## Hipótesis y falsadores

- Cuerda heterótica perturbativa unitaria con la identidad de anomalía
  universal de R8300, fermiones cargados de espín medio, sin contribución
  adicional a las trazas. Los niveles de color y débil coinciden en k.
  La hipercarga Y tiene nivel 5k/3 en la convención Q eléctrica = T3 + Y.
- Cada representación visible lleva etiquetas (p,q,n,y), índices de Dynkin
  de color, dimensión débil y seis veces Y. Impongo
  2(p−q)+3(n−1)+y = 0 módulo 6. Excluyo compensaciones del centro por
  cargas ocultas. Para R2431 basta esta condición en los fermiones sin masa.
- Tras restringir a color y electromagnetismo, el índice complejo se anula
  por representación. Así pueden emparejarse todos los estados de carga
  compleja sin romper esas fuerzas. Es una exigencia de masa posible,
  sin postular Higgs concreto ni demostrar masas. Fallaría con materia
  quiral adicional que permaneciera desemparejada bajo esas fuerzas.
- Se cuentan diferencias enteras entre una representación y su conjugada
  a mano fija. Se permiten pares arbitrarios. Los cinco índices orientados
  Q,U,D,L,E corresponden al doblete de quarks, antiquarks de tipo up y down,
  doblete leptónico y positrón. Exigir tres unidades netas de cada uno
  es más fuerte que observar tres familias ligeras tras mezclas y ruptura.

## Matriz entera

El presupuesto de peso izquierdo da la lista finita

    p+q ≤ k, 1 ≤ n ≤ k+1,
    (p²+pq+q²+3p+3q)/(3(k+3)) + (n²−1)/(4(k+2)) + y²/(60k) ≤ 1.

Se omite el peso oculto no negativo. Un descendiente afín de grado uno
solo cabe sobre peso cero y da corrientes reales. Tomo p>q o p=q con y>0.
El carácter de color se calcula restando la traza de los tensores simétricos.
Para cada peso (a,b) y w=1−n,3−n,…,n−1, la carga de prueba es
f=(a+b)A+bB+wC+yT. Denoto por Mj la suma firmada de f elevada a j.
En ocho dimensiones impongo coeficiente por coeficiente

    M1 = 0,   6 M5 = 5 k [A²+B²+(A+B)²+2C²+30T²] M3.

El 30 procede de 6² por 5/3 dividido por dos. El factor 5/6 es
5!/(3!·24) al quitar el término modular cuadrático del momento quinto
(peso 14, sin forma cuspidal). El peso 10 anula el primero. Como control
en cuatro dimensiones uso la familia habitual con M1=M3=0. Para la
restricción eléctrica agrupo cada multiplete de color por y+3w,
restando cargas opuestas si el color es real.

**R2431.** A nivel uno el rango es 6 de 6. A nivel dos es 13 de 17.
Al imponer Q=U=D=L=E=N la solución racional es única. En particular las
entradas (1,0,3,4) y (2,0,2,−1) valen −17N/139 y −15N/139. La integridad
obliga a que 139 divida N. Esto descarta N=3 incluso con otros multipletes
quirales. El 139 es un denominador de este sistema restringido.

## Traslación adicional y mínimo

**R2432.** Ahora exijo además la traslación elíptica del índice quiral
por el vector H formado por las diagonales (1,1,−2)/3 y (1,−1)/2 e Y.
Su carga es [2(a+2b)+3w+y]/6 y su norma cuadrada 2k. Si el carácter
completo con espín fijado es periódico por H y modular covariante sin
mezclar sectores ajenos, conjugar esa periodicidad por S da

    Z(τ,z+τH) = exp[−πi(2kτ+2(H,z))] Z(τ,z).

Igualando coeficientes, el peso cambia por (0,k,k,5k) y la altura por
carga + k. Solo uso la pared de carga −k, donde la altura se conserva.
Estas hipótesis globales requieren comprobación en cada construcción.
A nivel dos (0,−1,−1,−5) va a su opuesto. La antisimetría del índice
obliga a anular ahí la multiplicidad neta. El rango sube a 14.

Las tres columnas del núcleo reducido proyectan a (Q,U,D,L,E)

    (−4,−3,−3,12,12), (−3,−3,−2,−34,−34), (−7,−7,−7,10,10).

Las filas 10,13,16 (desde cero en el orden del programa) forman la identidad,
luego generan el núcleo entero. En particular L=E es par y
312U=268D+54Q+7L. Si Q=U=D=N positivo se exige 7L=−10N.

Permitiendo cinco índices distintos de al menos tres, minimizo la suma de
valores absolutos de los índices por dimensión visible. Las tres filas
libres tienen dimensiones 9,16,12. Para coste hasta 178 basta por tanto
la caja de radios 19,11,14. Un único vector consigue
cumplir todas las pruebas con coste a lo sumo 178. Tiene coordenadas
(2,0,−2), con índices (6,8,8,4,4) y coste 178. Se cuentan componentes
internas antes de la ruptura, sin polarizaciones ni conjugadas redundantes.

## Intento de refutación

**R2433.** A nivel tres hay 29 columnas y rango 19. En el mismo orden
lexicográfico del programa, el vector

    3,0,−3,0,0,0,0,−3,−3,−1,2,3,2,0,−1,0,−1,0,0,0,2,1,0,−1,−2,1,0,0,0

pasa todos los filtros, tiene coste 165 y los cinco índices iguales a tres.
Refuta extrapolar la exclusión a niveles mayores con estas ecuaciones.
Falta construir el carácter modular completo, comprobar las anomalías
ocultas y obtener el rango de masas en un único vacío. Ningún vector
del núcleo constituye por sí mismo una cuerda. Tampoco se seleccionan
dinámicamente los niveles bajos ni el número de dimensiones.

[Programa](../agents/astra/scripts/chiral_gap.py) y
[certificados](../tests/test_astra_chiral_gap.py). Ejecutar
`python -m pytest -q tests/test_astra_chiral_gap.py`.
