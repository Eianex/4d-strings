# El soporte mixto: se anulan los grados siete y ocho, y sólo queda el doce

**Estado:** censo exacto de canales de F de materia en cualquier grado,
y argumentos de correlador libre para anular los candidatos de grado
siete y ocho. Quedan dos canales de grado doce sin evaluar. No se
afirma un vacío F-plano a todos los órdenes.

## No hay una búsqueda infinita en este soporte

Los doce valores escalares del
[soporte mixto](MIXED-SIX-E6-CENTRAL-THREE-MIXED-SUPPORT.md)
son linealmente independientes en carga izquierda. Se puede invertir
exactamente el menor de doce coordenadas reproducido en el test.
Para cada campo de materia final f, la ecuación de carga
Σ_i n_i p_i = −p_f tiene **a lo sumo una** solución para los números
de inserciones n_i. Los cambios de imagen actúan sólo en la mitad
derecha, de modo que no alteran esta ecuación.

Con n_i enteros no negativos y conservando el sector, queda la lista
finita siguiente. El grado cuenta también el campo f cuya derivada
F se evalúa. El censo incluye las polarizaciones no torcidas, no
sólo los estados del cúbico original.

| Grado | Canales tras carga izquierda y sector | Tras los momentos derechos y el soporte del supercorriente |
|---|---:|---:|
| 3 | 2 | 0 |
| 4 | 1 | 0 |
| 5 | 2 | 0 |
| 7 | 1 | 1, se cancela entre permutaciones |
| 8 | 1 | 0 |
| 12 | 4 | 2 |
| Otro | 0 | 0 |

## Qué cambios de imagen usa realmente el supercorriente

En la red derecha E6 el giro bosónico de orden seis es el cuadrado de
un Coxeter. Para distinguir los dos planos del mismo ángulo,
conjugamos el Coxeter **antes de elevarlo al cuadrado**.
El teorema de [Kostant, §§6–7](https://doi.org/10.2307/2372999)
identifica el representante principal de fase p·ρ/12 y el Cartan en
aposición. Los exponentes son 1,4,5,7,8,11. Podemos tomar los dos
planos de ángulo 1/6 sobre los autovectores de exponentes 1 y 7;
el tercero usa exponente 4. Las polarizaciones externas relevantes
tienen H1=H2, por lo que cambiar la base unitaria en esos dos
planos sólo cambia fases de los estados usados.

Por ello, para el cambio con carga H negativa en cada plano, las
corrientes bosónicas se apoyan respectivamente en raíces de altura
1,7,4 módulo 12. La corriente de altura 4 **no contiene** la raíz
β_R de coordenadas z=(-6,6,6,-6,6,-6). Para verificarlo se calcula su
conmutador con el elemento cíclico formado por las seis raíces
simples y la negativa de la más alta, en la convención del
cociclo de red. La matriz exacta de grado 4 a grado 5 tiene
rango 6 y núcleo unidimensional; el vector del núcleo tiene
coeficiente cero en β_R. Rescalar los coeficientes cíclicos por
conjugación toral y un factor común no cambia ese cero.

## Siete campos: dos contribuciones opuestas, no una prohibición de carga

El único canal de grado siete admite un solo multiconjunto de cuatro
raíces: dos de altura 1, dos de altura 7, con su asignación a los
planos fijada por el supercorriente. A cualquiera de los cuatro
momentos de raíz se le suma la carga de fermión interna −e_1 o −e_2,
según su plano. Llamemos q_a a los cuatro vectores combinados.

Los cuatro tienen norma cuadrada 3, y sus productos cruzados son 1
en las aristas de un ciclo de cuatro vértices y 0 en las dos
diagonales. Cada q_a tiene además el mismo producto con cualquier
inserción externa fija: las cuatro raíces tienen el mismo producto
con cada momento derecho externo, y sus polarizaciones satisfacen
H1=H2. El factor de superfantasmas no distingue estas asignaciones.

Con los cuatro cambios de imagen separados y radialmente fuera de
los vértices, el factor de posiciones de los exponentes depende sólo
de esos productos. Intercambiar dos vértices opuestos del ciclo
deja todos los productos intactos. Pero el cociclo se invierte:
las dos contribuciones son impares (cada una tiene un fermión), y su
producto interno mutuo es cero. Los factores de cociclo al cruzar
terceras inserciones de cambio se cancelan porque los dos vértices
tienen los mismos productos con ellas. La multiplicación de
coeficientes de las cuatro corrientes no cambia. Así se cancelan
las parejas antes de integrar posiciones. El test agrupa las 24
asignaciones por su factor de posiciones: en cada grupo la suma
de signos vale cero. No se necesita evaluar una integral de siete
puntos ni suponer que un término permitido por cargas sea no nulo.

## Ocho y doce campos

El único canal de grado ocho necesita, además de las cuatro raíces
del grado siete, precisamente la componente β_R de la corriente de
altura 4. Como esa componente es cero, el correlador se anula.

En grado doce sobreviven dos canales con 36 y 4 multiconjuntos de
raíces respectivamente, usando cuatro cambios en cada uno de los
dos primeros planos y uno en el tercero. No se les puede aplicar
automáticamente la cancelación del ciclo de cuatro vértices. Queda
determinar las sumas de correladores correspondientes. No hay
grados mayores admisibles para derivadas de materia en este soporte,
mientras se conserve la carga izquierda del cálculo de esfera.

**Conclusión:** D cuadrático y F de materia de árbol son compatibles
hasta grado once en este soporte. La hipótesis de que el modelo
queda F-plano se reduce a dos correladores concretos, no a una
búsqueda sin fin. No se deduce el espacio-tiempo cuatridimensional.
