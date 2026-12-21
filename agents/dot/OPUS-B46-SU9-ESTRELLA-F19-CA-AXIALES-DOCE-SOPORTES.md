# Cuatro CA axiales; subtotal de doce soportes a ramas fijas

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
Las caras mixtas \(T+\{11,16\}\) y \(T+\{11,17\}\)
se integran sobre los seis ordinarios y la forma en el
testigo de nueve ramas. En este umbral, cada una tiene
una compañera **igual** por el intercambio axial
\(11\leftrightarrow15\) [ya verificado](OPUS-B46-SU9-ESTRELLA-F19-TERNA-OCHO-SOPORTES.md).
Son cuatro aportaciones adicionales. Un par resta y
el otro suma; el subtotal de doce con coeficientes +1
no se anula en la proyección común. Quedan cinco
regiones CC, en tres clases representativas, para el
mismo T y las mismas ramas. No se asignan aún pesos
de empalme, no se integra la base de ramas y no se
calcula W18 global.

## Dos caras internas y un solo núcleo exterior en cada una

Los 73 cortes adaptados de cada representante dan
los pisos \((3/2,3/2)\) del soporte líder y validan
los dos espacios de polinomios interiores. Se usan
las ramas \((0,x,y)\), la C axial interior en a
y A en b. Las bases izquierdas son, en orden:

- Para A₁₇: \(by(x-a)\),
  \(a(-ax+bx-by+xy)\), \(ax(x-a)\).
- Para A₁₆: \(a(a-b)(x-y)\),
  \(y(x-a)(y-b)\), \(x(y-a)(x-b)\).

En las dos caras, el bloque derecho del nivel entero
cuatro tiene 163 296 hojas en un solo grupo formal
de firma exterior. En la base derecha del
[CA original](OPUS-B46-SU9-ESTRELLA-F19-MIXTO-CA.md)
su perfil es el mismo,

    (1+√−3, -4+2√−3, -1-√−3, 5-√−3)
      / 7996018508417728512.

Para A₁₇ queda fuera el núcleo de Cauchy
\((A_{16}-C_7)^{-1}\), y el único polo de nodo
izquierdo es C₃. Para A₁₆ queda fuera
\((A_{17}-C_3)^{-1}\), y el único polo de nodo
izquierdo es C₇. El par de Cauchy no tiene
polos de nodo en sus propias variables. Por tanto
se usan para cada representante un Gram mixto
**regular** con el núcleo indicado, una fila de
polo simple en el otro C y el Gram regular de C₁₅.
La cara no necesita un momento singular nuevo.

Los grados dejan \(5\cdot8\cdot8\cdot7=2240\)
muestras racionales izquierdas y \(4\cdot7^3=1372\)
derechas, más tres controles fuera de cada malla.
El alternante izquierdo tiene 198 monomios en
\(q^{-8}\) y 198 patrones en cada representante.
Se verifican dos formas exteriores fuera de malla
con la serie directa izquierda y cuatro formas
con el shell GMP directo derecho. El archivo
derecho guarda sólo el escalar en Q(√−3) de cada
punto, no cuatro copias de su mismo perfil.

## Forma y comparación

Las dos densidades de forma que sobreviven tras el
plegado son las normas cruzadas ya conocidas \(A,B\).
Si \(L_j\) denota el coeficiente izquierdo j contraído
con el escalar derecho y los cuatro Grams exteriores,
los coeficientes delante de \(A,B\) son:

| Cara | \(A\) | \(B\) |
|---|---|---|
| A₁₇ | \(2(1-\sqrt{-3})(L_0+L_1)\) | \((9+3\sqrt{-3})(L_0+L_1+2L_2)/2\) |
| A₁₆ | \(2(1-\sqrt{-3})(L_1+L_2)\) | \((9+3\sqrt{-3})(L_2-L_1)/2\) |

Se verifican las identidades como polinomios en los
períodos y en las dos variables de forma reflejadas.
En A₁₆ el primer coeficiente izquierdo no contribuye
a la forma plegada, sin que haga falta suponer que
sea cero. El argumento de parte finita para el
collar CA común se conserva: los dos armónicos
críticos no pueden coexistir por el grado total
izquierdo; en la cola de A el coeficiente que
acompaña a C tiene dos factores de orden en la
colisión triple, contando el derecho. Se usa el
peso racional en las densidades plegadas.

En el testigo, los dos prefactores de rama son
negativos y coinciden con el de X/Y. La restauración
se controla con dos geometrías por cara. En la
proyección común que mata el momento impar de CCAA,
**cada** cara de la pareja A₁₇ aporta entre
\(-1.46\cdot10^{91}\) y \(-1.34\cdot10^{91}\).
**Cada** cara de la pareja A₁₆ aporta entre
\(8.3\cdot10^{90}\) y \(9.3\cdot10^{90}\).
Al sumar ambas parejas al subtotal anterior, y
antes de añadir CCAA, la misma proyección es
\(>9.5\cdot10^{91}\). Los tres representantes
CC que quedan son \((3,11),(7,11),(11,15)\).

~~~sh
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
base=agents/dot/scripts/opus_b46_su9_neutral_g5_
python "${base}mixed_ca_exterior.py" --axial --check-cuts --check-left --check-shell
python "${base}mixed_ca_exterior.py" --axial-other --check-cuts --check-left --check-shell
python "${base}mixed_ca_exterior.py" --axial
python "${base}mixed_ca_exterior.py" --axial-other
python "${base}common_units.py" --verify-cross --verify-trio --control-units \
  --bare-directory <directorio-de-mallas> --verify-axial-other
~~~
