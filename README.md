# Black-Scholes & Monte Carlo Option Pricing Simulator

A Python implementation of the **Black-Scholes-Merton** model for pricing European Call and Put options, complete with **Put-Call Parity** verification, **Greeks** sensitivity analysis (Delta, Gamma, Vega), and **Monte Carlo simulation** convergence visualization.

## Features

- **Analytical Pricing:** Exact European Call and Put option prices using the Black-Scholes formula.
- **Put-Call Parity Check:** Automated verification of the no-arbitrage parity relationship.
- **Risk Sensitivities (Greeks):** Computation of Delta ($\Delta$), Gamma ($\Gamma$), and Vega ($\mathcal{V}$).
- **Monte Carlo Simulation:** Vectorized Geometric Brownian Motion (GBM) simulation using NumPy.
- **Convergence Visualization:** High-resolution Matplotlib plot illustrating Monte Carlo convergence toward the analytical price.

---

## Mathematical Background

> **Mathematical Derivation:** A step-by-step derivation using Itô's Lemma, martingale pricing, Put-Call Parity, and partial derivatives for the Greeks is available in [docs/derivation.md](docs/derivation.md).

### 1. Black-Scholes-Merton Formula

For a non-dividend-paying underlying asset with spot price $S$, strike price $K$, time to maturity $T$ (in years), risk-free rate $r$, and annualized volatility $\sigma$:

$$C = S \cdot N(d_1) - K e^{-rT} \cdot N(d_2)$$

$$P = K e^{-rT} \cdot N(-d_2) - S \cdot N(-d_1)$$

where:

$$d_1 = \frac{\ln(S / K) + \left(r + \frac{\sigma^2}{2}\right)T}{\sigma \sqrt{T}}, \quad d_2 = d_1 - \sigma \sqrt{T}$$

### 2. Put-Call Parity

$$C - P = S - K e^{-rT}$$

### 3. The Greeks

| Greek | Call | Put | Description |
| :--- | :---: | :---: | :--- |
| **Delta ($\Delta$)** | $N(d_1)$ | $N(d_1) - 1$ | Sensitivity to underlying price ($S$) |
| **Gamma ($\Gamma$)** | $\frac{N'(d_1)}{S \sigma \sqrt{T}}$ | $\frac{N'(d_1)}{S \sigma \sqrt{T}}$ | Rate of change of Delta |
| **Vega ($\mathcal{V}$)** | $S N'(d_1) \sqrt{T}$ | $S N'(d_1) \sqrt{T}$ | Sensitivity to volatility ($\sigma$), scaled per 1% |

### 4. Monte Carlo Simulation

Terminal asset prices $S_T$ are simulated under Geometric Brownian Motion:

$$S_{T,i} = S \cdot \exp\left(\left(r - \frac{\sigma^2}{2}\right)T + \sigma \sqrt{T} Z_i\right), \quad Z_i \sim \mathcal{N}(0, 1)$$

The option price is estimated by discounting the average payoff:

$$\text{Price}_{\text{MC}} = e^{-rT} \cdot \frac{1}{N} \sum_{i=1}^{N} \text{Payoff}(S_{T,i})$$

---

## Convergence Visualization

Running the script generates `convergence.png`, showing how the Monte Carlo estimate stabilizes around the exact Black-Scholes price as the number of simulations increases from $10^2$ to $10^5$:

![Monte Carlo Convergence to Black-Scholes](convergence.png)

---

## Project Structure

```text
black-scholes-simulator/
├── docs/
│   └── derivation.md   # Step-by-step mathematical derivation
├── black_scholes.py    # Core pricing, Greeks, Monte Carlo, and plotting
├── requirements.txt    # Python dependencies
├── convergence.png     # Generated convergence plot
└── README.md           # Project documentation
