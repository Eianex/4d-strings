# R061. La primera compensación del signo en el sector sin giro

**Cálculo exacto y argumento de niveles.** Usamos el giro derecho y los dos
pegados de [R058](orbit-twist.md), con las fases de [R060](twist-powers.md).
Fijamos el peso fermiónico derecho z=p+q de [R054](spin-orbit.md) y buscamos
un factor bosónico que compense su signo. Consideramos solo estados sin
torsión espacial. La [prueba](../tests/test_orbit_twist.py) recorre las dos
clases no triviales de E₆ en ambos pegados.

## Cuatro combinaciones por cada momento izquierdo

En la clase trivial el vacío bosónico tiene signo positivo. Los osciladores
bosónicos sin giro cuestan al menos una unidad de peso, igual que las raíces
de E₆. En las otras dos clases el mínimo ya aparece en peso 2/3 y tiene
27 momentos por clase, según [R056](orbit-lattice.md). La izquierda debe
pertenecer a la clase emparejada. Como el giro solo actúa en la derecha,
fijamos un momento mínimo izquierdo y seguimos los 27 derechos.

Las reflexiones simples generan los 27 puntos a partir de w o −w. El giro
los permuta en cuatro ciclos de longitud seis y uno de longitud tres.
El código multiplica los signos del cociclo a lo largo de cada ciclo para
los 27 compañeros izquierdos, ambas clases y ambos pegados. Todos los
productos valen +1. Podemos reordenar las fases de los estados a lo largo
de cada ciclo para que el giro avance un lugar sin signo residual.

En un ciclo de seis, si v es el estado inicial y g la acción con sus signos,
la combinación v−gv+g²v−g³v+g⁴v−g⁵v cambia de signo. En el ciclo de tres
no puede ocurrir, pues tres cambios de signo no devuelven v. Así hay cuatro
compañeros independientes para z por momento izquierdo y clase. Es el
primer peso posible bajo las hipótesis anteriores.

| Potencia insertada en la traza | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| Traza en los 27 momentos | 27 | 0 | 0 | 3 | 0 | 0 |
| Traza al incluir z | 27 | 0 | 0 | −3 | 0 | 0 |

El promedio de la segunda fila es (27−3)/6=4. Equivalentemente, para
fases exp(2πij/6) con j de cero a cinco las multiplicidades bosónicas son
(5,4,5,4,5,4). Cada ciclo largo aporta una de cada y el corto solo aporta
las de j par.

## Qué ve la helicidad

Sea X una variable que marca el doble de la helicidad externa y U=X+X⁻¹.
Contamos los pesos vectoriales con signo positivo y los espinoriales con
signo negativo. Para una inserción k, cada peso s aporta además la fase
exp(2πik v·s) de R060, multiplicada por la primera fila de la tabla en
las clases no triviales. En la clase cero, con el vacío bosónico, ese
multiplicador es uno para cualquier k. Tomar el promedio selecciona la
fase total uno. El código calcula los seis coeficientes del polinomio de
fases módulo t⁶−1, con t marcador de una unidad de fase.

| Capa derecha proyectada | Vector | Espinor | Diferencia |
|---|---|---|---|
| Vacío de E₆ | X²+X⁻² | X+X⁻¹ | (U−2)(U+1) |
| Un grupo de 27 | 5(X²+X⁻²)+26 | 18(X+X⁻¹) | (U−2)(5U−8) |

La capa de 27 deja 36 estados de cada signo. Sin distinguir helicidades
ambas diferencias se anulan. La prueba incluye las dos elecciones de
levantamiento y las dos quiralidades, incluida la de d+H de R054.
Estas son trazas derechas por momento izquierdo, sin multiplicar por los
estados fermiónicos de la izquierda.

## Un emparejamiento con niveles iguales

**Hipótesis adicional.** Elegimos dos copias transversales con ocho bosones
reales y ocho fermiones reales por lado. Así cada carga central es
8+8/2=12 y la resta en el exponente del carácter es 12/24=1/2.
En la izquierda tomamos el fermión externo de peso 1/2 y un momento mínimo
de la clase requerida. En la derecha tomamos z y una de las cuatro
combinaciones. En ambos lados el peso es 1/2+2/3=7/6. Tras la resta queda
2/3 en ambos, por encima del nivel cero. Esta igualdad sirve para las
dos formas de emparejar las clases. El contenido transversal se eligió
para este contraste y no se dedujo de la regla de divisores.

No se han incorporado las trazas con torsión espacial ni probado la
consistencia modular del conjunto. El mínimo no es una cota para los
sectores torcidos ni para otros contenidos izquierdos.
