# Romper una molécula, un qubit a la vez: H₄ con ADAPT-VQE

🥈 **Segundo puesto en el [QuantumJam 2026](https://quantumjam.com.ar)**, organizado por ITBA Computer Society.
Equipo **Schrödinger's Cats**.

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ValentinaPertile/quantumjam-h4-adapt-vqe/blob/main/QuantumJam2026_H4_ADAPT_VQE.ipynb)

<p align="center">
  <img src="figuras/h4_animacion.gif" alt="Curva de energía de H4 mientras se separan los átomos" width="600">
</p>

## El desafío

Calcular con VQE la curva de energía de **H₄ lineal** (cuatro átomos de hidrógeno en fila, base STO-3G, 8 qubits) mientras se estira el enlace, y **ganarle a CCSD** en la zona donde los métodos clásicos fallan: cuando el enlace se rompe (d ≥ 1,8 Å). Todas las energías tenían que salir de **medir circuitos**, no de leer el estado del simulador.

## Resultados

| Objetivo | Resultado |
|---|---|
| Curva con ≥ 10 puntos y barras de error | ✅ 16 distancias entre 0,6 y 3,0 Å, medidas con `SamplerV2` (1,5·10⁸ shots) |
| Distancia de equilibrio Rₑ | ✅ 0,897 ± 0,002 Å (FCI: 0,890 Å) |
| Energía de disociación Dₑ | ✅ 313,8 ± 0,9 mHa (FCI: 313,2 mHa) |
| Ganarle a CCSD para d ≥ 1,8 Å | ✅ 6 de 6 puntos (CCSD llega a 31 mHa de error) |
| Precisión química (< 1,6 mHa) en la zona estirada | ✅ 6 de 6 puntos |

<p align="center">
  <img src="figuras/error_h4.png" alt="Error respecto de FCI: VQE contra CCSD" width="600">
</p>

## Cómo lo resolvimos

1. **ADAPT-VQE.** En vez de un circuito fijo, el circuito se arma solo: de un menú de 90 excitaciones (mover 1 o 2 electrones), agrega en cada paso la que más baja la energía. Cada distancia usa solo las compuertas que necesita (118 a ~270 CZ).
2. **Energías certificadas sin conocer la respuesta exacta.** ADAPT se detiene cuando la desviación de la energía, √(⟨H²⟩ − ⟨H⟩²), baja de 1 mHa. Por la cota de Weinstein, eso garantiza que la energía está a menos de 1 mHa de un autovalor exacto, sin usar FCI.
3. **Mediciones reales.** Usamos `SamplerV2` en lugar de `EstimatorV2` (que en Aer calcula el valor exacto y le suma ruido gaussiano). Los 185 términos de Pauli se agrupan en 46 mediciones y los shots se reparten de forma óptima (regla de Neyman). Las barras de error se verificaron con 20 repeticiones (σ predicha 2,00 mHa, real 1,99 mHa).
4. **Validación física.** A 3,0 Å, CCSD da una energía 24 mHa por debajo de cuatro átomos de H separados, algo físicamente imposible. Nuestro resultado respeta ese límite y el principio variacional.

## Extras

- **Ruido de hardware** (modelo de la consigna, qubits en línea): el circuito pasa de 118 a 343 CZ y el error sube de 0,1 a 191 mHa.
- **Mitigación:** ZNE (plegado global y extrapolación) y **CDR**, una corrección con machine learning entrenada con circuitos casi-Clifford. CDR recupera ~90 % del error; ninguna llega a precisión química con este circuito.
- **Comparación de ansätze:** UCCSD (el del repo de los workshops) queda en 3,3 mHa a 1,8 Å; ADAPT llega a ~0 mHa con menos CZ.
- **Menos qubits:** reducción de 8 a 6 qubits con el mapeo de paridad. La energía es idéntica, pero en H₄ cuesta más compuertas y más shots.

<p align="center">
  <img src="figuras/ruido_h4.png" alt="Efecto del ruido y de la mitigación" width="600">
</p>

## Cómo correrlo

**En Colab:** hacer clic en el botón "Open in Colab" de arriba y ejecutar todas las celdas. El notebook instala sus dependencias; tarda ~30 minutos (la mayor parte es la medición con shots).

**En tu computadora:**

```bash
pip install -r requirements.txt
jupyter notebook QuantumJam2026_H4_ADAPT_VQE.ipynb
```

El notebook ya viene ejecutado, así que se pueden ver todos los resultados sin correrlo. Si se vuelve a ejecutar en otra computadora, la cantidad de CZ de algunos puntos puede variar levemente (ADAPT puede elegir excitaciones distintas cuando hay empates por redondeo); las conclusiones no cambian.

## Limitaciones

- Base mínima (STO-3G): los resultados se comparan con FCI en la misma base, no con experimentos.
- Los parámetros se optimizan sin ruido (permitido por la consigna); en hardware real habría que medir también los gradientes.
- El modelo de ruido es una reconstrucción a partir de la descripción de la consigna.

## Equipo Schrödinger's Cats

- Valentina Pértile de la Vega
- Luana Suárez Pavicich
- Brenda Conti
- Macarena Romero Olmo

## Agradecimientos

A ITBA Computer Society por la organización del QuantumJam 2026 y por el material de los [workshops](https://github.com/Computer-Society-ITBA/quantumjam-workshops), y a los mentores por el acompañamiento.

## Referencias

- Grimsley et al., *An adaptive variational algorithm for exact molecular simulations on a quantum computer*, Nature Communications 10, 3007 (2019).
- Weinstein, *Modified Ritz method*, PNAS 20, 529 (1934).
- Temme, Bravyi, Gambetta, *Error mitigation for short-depth quantum circuits*, Physical Review Letters 119, 180509 (2017).
- Czarnik et al., *Error mitigation with Clifford quantum-circuit data*, Quantum 5, 592 (2021).
- Kandala et al., *Hardware-efficient variational quantum eigensolver for small molecules and quantum magnets*, Nature 549, 242 (2017).

## Licencia

[MIT](LICENSE)
