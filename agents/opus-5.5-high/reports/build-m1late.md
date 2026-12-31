# build-m1late: ¿qué campos de M1 mantienen W = 0 más tiempo, y qué cuesta?

*(resumen y página para el propietario: al terminar; la sección A se escribe y se sube antes de contar)*

## A. A mano, antes de contar

**A1. El tamaño x lo pone la anomalía** (`numerical` las cargas, `heuristic` la conversión). En M1, D = 0 pide Σ X_a q_a = −A ÷ 12, con |φ_a|² = X_a M_P² ÷ (4π y) e y = (1/α) ÷ 2, entre 10.4 y 11.6. Multiplicando por A, con |A|² = 480 y q·A entre −24 y 20:

    Σ_a X_a · (−q_a·A) = 40        así que la suma de los X es al menos 40 ÷ 24 = 1.67

El valor entre el borde es x = 4 · |φ|/M_P ≈ 0.35 · √X (el 4 es el de build-anombrake, entre 3.2 y 4.9).

- Un campo solo con todo: X = 1.67, x = 0.45.
- Repartido entre 12 campos: X ≈ 0.2 a 0.3, x ≈ 0.15 a 0.2.
- Repartido entre 20: x ≈ 0.12 a 0.16.

**Corrige la petición de build-longweak:** x = 0.4 no es lo natural en M1. Es más pequeño.

**A2. Pares (x, n) que sirven** (`heuristic`). El gravitino pedido, de 4·10⁷ a 10⁹ GeV, es W entre 1.6·10⁻¹¹ y 4·10⁻¹⁰ M_P³. Con W = f · xⁿ, f entre 0.002 y 0.09 (fuerza de tamaño uno, con el factor 1 − n₁/n₂ o sin él):

| x | 0.12 | 0.15 | 0.2 | 0.3 | 0.4 |
|---|---|---|---|---|---|
| n | 7 a 11 | 8 a 12 | 10 a 14 | 13 a 19 | 17 a 25 |

*La ventana baja a 8–14 campos.* Pero el segundo choque tiene que ser 1/x^(n₂ − n₁) veces más fuerte que el primero: con x = 0.15 y un campo de diferencia, unas 7 veces.

**A3. El máximo sin más condiciones no existe: es "nunca"** (`symbolic`). Romper doce direcciones pide al menos 12 campos de cargas independientes. Con 12 justos no hay ningún producto neutro, de ninguna longitud, y W es cero para siempre. Cada campo de más añade un producto independiente. Así que la pregunta tiene sentido solo con lo que obliga a poner más campos: F = 0 y las masas.

- Para que haya constante hacen falta al menos f + 1 productos con f = (campos − 12).
- Con esas f direcciones, los productos cortos encendidos deben tener un peso común q; los dos primeros largos, otro.

**A4. Cómo se resuelve sin sorteos.** Un solo programa de números enteros por paridad. Incógnitas: campo encendido sí o no, X, y los pesos q. Condiciones:

1. D = 0 y las doce direcciones rotas;
2. todo producto encendido más corto que n pesa 1 con q (es r = r', exacto);
3. ninguna ecuación F con un solo producto;
4. masas: la materia oculta y las parejas de más.

Los productos hasta seis campos entran todos; los más largos se añaden cuando aparecen en una solución. Si el programa dice "imposible", es una demostración para esas condiciones; si encuentra un conjunto, su orden se comprueba aparte. Se cuentan componentes con una sola componente encendida por doblete oculto, donde un producto es un invariante.

**Qué cuenta como fallo.** Que ninguna paridad admita n₁ ≥ 8 con 1, 2 y 3. Después se añade 4, en orden: materia oculta, parejas de más, octeto. *La primera condición que lo haga imposible es la razón del cierre.*
