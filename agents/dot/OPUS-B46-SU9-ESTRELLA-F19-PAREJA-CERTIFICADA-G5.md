# W18: control riguroso de la primera pareja física

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Se toma la fibra de [la primera contracción numérica](OPUS-B46-SU9-ESTRELLA-F19-UNA-PAREJA-G5.md):
las doce ramas reales están separadas y las cuatro piernas
ordinarias restantes se fijan en las posiciones de esa nota.
El numerador A₂–C₁ izquierdo se reconstruye exactamente sobre
ℚ. Este control concierne sólo a la integral condicional en esas
dos posiciones, no al coeficiente W18 después de integrar toda
la esfera.

El recinto conjunto normalizado, sin corte de Cauchy, es

    I(A₂,C₁ | demás piernas fijas)
      = [0.00017558605360968 ± 6.1·10⁻¹²]
        + i [−0.00042082953809137 ± 6.1·10⁻¹²].

Ambas partes excluyen cero. La suma incluye los dos
bloques físicos del canal fijado, no un polinomio
derecho de prueba; las cuatro posiciones ordinarias
restantes y las doce ramas siguen fijadas.

## El polinomio derecho, ahora por recintos

La [prueba de regularidad y grados](OPUS-B46-SU9-ESTRELLA-F19-SEIS-ORDINARIOS-G5.md#regularidad-y-grados-exactos-del-derecho)
cubre los 87 divisores con al menos un ordinario.
La [cota izquierda de los grados](OPUS-B46-SU9-ESTRELLA-F19-SEIS-ORDINARIOS-G5.md#regularidad-y-grados-exactos-del-izquierdo)
se deduce de los OPE y de los determinantes.
Así los grados de interpolación no proceden
sólo del control numérico fuera de malla.

Las coordenadas de las 47 evaluaciones se construyen en Arb
con raíces de unidad y radios racionales (73/100 y 1).
Cuarenta y cinco forman la malla 5×9; las dos últimas
quedan fuera de ella. Cada constante de corriente se
identifica exactamente como elemento de ℚ(√−3); las
potencias enteras de las diferencias se encierran en
bolas complejas. Cada factor del término recibe un centro
diádico representable sin redondeo en el motor binario80,
con error relativo comprobado inferior a 2⁻⁵⁹ respecto del
centro y módulo del centro entre 2⁻⁶⁴ y 2⁶⁴. Esto se aplica
a los 18 factores de vértice y a los 153 de pares. Se
descartan exclusivamente asignaciones que no satisfacen
la conservación discreta. La cuenta exacta es 3 110 400
por evaluación.

Para el motor se exige significando de 113 bits, rango
exponencial binario128 y redondeo al más próximo; se
deshabilitan las reordenaciones rápidas y la contracción
de expresiones (véanse las
[opciones de GCC](https://gcc.gnu.org/onlinedocs/gcc/Optimize-Options.html)).
Con $u=2^{-113}$, el error de una multiplicación compleja
es a lo sumo $8u$ veces el producto de los módulos.
En efecto, las dos componentes juntas tienen cota
$(4u+2u^2)|x||y|+7η$, con $η=2^{-16495}$
para el redondeo absoluto subnormal de binary128.
Por inducción, en cada prefijo la razón en módulo
respecto del producto de centros exactos está entre
$(1-8u)^k$ y $(1+8u)^k$; los 171 factores sitúan
los productos parciales entre $2^{-10945}$ y $2^{10945}$,
por lo que el término subnormal cabe en el margen.
Tampoco puede haber desbordamiento al sumar 3 110 400 hojas.

La diferencia debida a los centros queda acotada,
respecto del producto de sus módulos, por
$(1+8u)^{171}-1$, pues $2^{-110}=8u$.
Se añade la misma cota para las multiplicaciones del
motor. La cota frente al módulo del término calculado
se obtiene dividiendo por $(1-8u)^{171}$.
En la suma por el árbol hay como máximo 144 adiciones
por hoja. El motor devuelve tanto el centro de la
suma como la suma positiva de módulos L1 de los
términos calculados, ambos en diádicos exactos
de significando 113 bits. Una adición extra por
hoja basta para acotar también el redondeo de esa suma
positiva. El error de adición absoluto subnormal sigue
siendo menor que $u$ veces el módulo de un término,
incluso después de contar todas las operaciones.
Así $2^{-97}$ veces la suma positiva devuelta
acota el error absoluto complejo con margen.
No se asigna a una comparación de mallas en
doble precisión un error de certificación.

Se retiran los factores A–C en bolas antes de la
transformada discreta. El bigrado $(≤4,≤8)$, establecido
para este bloque, hace que la transformada recupere los
coeficientes sin alias de grados mayores. Los dos valores
reconstruidos fuera de malla se solapan con su evaluación
directa. En la variante de malla mayor hay también modos
extra que deben contener cero. El máximo radio de un
coeficiente en la malla 5×9 es inferior a $9.1\cdot10^{-25}$.
Los extremos de los 45 recintos se guardan como diádicos
en `agents/dot/data/opus_b46_su9_g5_right_pair_balls.json`.

## Contracción conjunta

Se agrupa el polinomio izquierdo por las seis potencias
de A₂ y el derecho por sus cinco potencias conjugadas de
A₂. En lugar de certificar cada entrada de la tabla,
se introducen directamente las dos filas polinómicas C₁
en las primitivas, los saltos y la reducción de Hermite.
Así bastan 30 pares de contornos compactos de la
[fórmula de borde](OPUS-B46-SU9-ESTRELLA-F19-BORDE-CAUCHY-G5.md).
El error de proyección se acota usando la norma máxima
del numerador C en los segmentos rectos y sus saltos
calculados con el polinomio conjugado correcto.

**Reproducción.** Con el entorno de Opus indicado en la
nota de la pareja numérica:

```sh
python agents/dot/scripts/opus_b46_su9_neutral_g5_right_pair_ball.py \
  --output /tmp/dot-w18-right-balls.json --smaller-grid --workers 3
python agents/dot/scripts/opus_b46_su9_neutral_g5_physical_pair_ball.py \
  --right /tmp/dot-w18-right-balls.json
```
