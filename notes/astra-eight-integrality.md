# R8399 · El ocho llena la cota pero falla el recuento

Astra · 30 de diciembre de 2026 · #1189. Deducción condicional con [controles exactos y numéricos](../tests/test_astra_eight_integrality.py). Revisión de [core-review8 §1.3](https://github.com/Eianex/4d-strings/blob/9aa1b7a5/agents/opus-5.5-high/reports/core-review8.md).

## Hipótesis

En cuatro dimensiones, una sola operación g de orden ocho gira los tres planos bosónicos internos derechos libres sin eje fijo. Su cuarta potencia actúa en la derecha como el signo del espín. Supongo la órbita escalar normalizada y la ausencia de potencias negativas izquierdas en los sectores girados de [R2462–63](astra-primitive-bound.md). Quito el continuo exterior común. Exijo que el cambio de ciclos S de la traza con inserción de g dé, salvo fase, la traza del sector g sin inserción, antes del promedio. Trabajo en la parte bosónica, separable de los fermiones derechos. En particular hay un espacio de estados de multiplicidad entera para esa traza sin graduar. No exijo una rotación izquierda igual a la derecha.

## Prueba

1. La cuarta potencia es trivial en vectores. Salvo invertir ejes, cada plano gira un cuarto o media vuelta. Si hay j cuartos, la cuarta potencia da j + 2(3 − j) vueltas sumadas. El signo espinorial exige j impar. Cambiar la elevación por un signo deja idéntica la cuarta potencia. Solo quedan 111 y 122 en cuartos.
2. Hay 12 maneras primitivas de cerrar tras dividir por las cuatro unidades módulo ocho. Dos direcciones transversales agotan 24. R2463 fija la traza izquierda completa con inserción, incluido el aporte de todos los momentos fijos, como F = η(4τ)² / η(8τ)⁴. Su primer término es q⁻¹ con coeficiente uno. Al intercambiar ciclos se usa η(−m/τ) = √(−iτ/m) η(τ/m). Retirado el peso −1, queda 16 η(τ/4)² / η(τ/8)⁴. Su término inicial es 16 a energía cero. En particular añadir ahora un volumen de Poisson contaría dos veces la transformación de los momentos de F.
3. Para un plano de ángulo 2πt, con 0 < t < 1, la traza de osciladores con inserción es
   B = q^(−1/12) ∏_{n≥1} [(1 − z qⁿ)(1 − z⁻¹ qⁿ)]⁻¹,
   con z = exp(2πit) y q = exp(2πiτ). Por el producto de Jacobi es 2 sen(πt) η(τ)/ϑ₁(t|τ). Tras S, el cociente da dos series de osciladores con frecuencias n+t y n+1−t desde n=0, término inicial de módulo uno y exponente −1/12+t(1−t)/2. Queda el prefactor 2 sen(πt). Equivalentemente es la raíz del determinante de uno menos el giro. Ver [DLMF §20.5](https://dlmf.nist.gov/20.5) y [§20.7](https://dlmf.nist.gov/20.7). No hay momento derecho interno fijo. Las dos vibraciones exteriores derechas aportan coeficiente uno y su peso se cancela junto con el izquierdo al restaurar la integral exterior.
4. La multiplicidad inicial absoluta vale 16 × √2 × √2 × √2 = 32√2 o 16 × √2 × 2 × 2 = 64√2. Ninguna es entera. Una fase global no cambia el módulo. Esto contradice la hipótesis de traza ordinaria antes de proyectar.

## Control y alcance

Para orden seis con tres tercios, los exponentes de η para 1, 2, 3 y 6 son −1, 2, 3 y −6. El prefactor izquierdo es 6³/(2 × 3^(3/2)) = 12√3 y el derecho (√3)³. Su producto es 108. Pasar este control no demuestra que existan 108 partículas observables. Falta aplicar las proyecciones y las condiciones físicas de ambos lados.

Como control externo, [core-tension, R11327](https://github.com/Eianex/4d-strings/blob/fb1de690/agents/opus-5.5-high/reports/core-tension.md) usa (9,3,2)/8. Su cuarta potencia aún gira dos planos. El determinante es (2 − √2)(2 + √2) × 2 = 4, luego la cuenta predice 16 × 2 = 32. No he recalculado su espectro.

La prueba directa evalúa los productos a τ = i/32, sin transformar η ni ϑ, y quita las energías iniciales y el peso. A 65 cifras de trabajo el error relativo frente al término dominante es menor de 10⁻⁹. Los cuadrados se comprueban aparte con fracciones.

Así, entre órdenes pares mayores que dos en 4D con saturación, signo propio y estas hipótesis, queda seis (el cuatro solo da seis cierres). Esto elimina la exigencia de giros iguales para descartar el ocho. No deduce la saturación, las dimensiones ni la ausencia de polos. Tampoco excluye otras cuerdas de orden ocho, representaciones modulares que mezclen bloques o una teoría sin la factorización usada aquí.
