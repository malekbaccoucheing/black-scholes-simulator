# Mathematical Derivation of the Black-Scholes-Merton Model

**Author:** Malek Baccouche

This document presents the complete mathematical derivation of the European option pricing formulas, the Monte Carlo terminal price equation, and the Greeks implemented in `black_scholes.py`, using stochastic calculus (Itô's Lemma) and martingale properties.

---

## 1. Asset Dynamics and Itô's Lemma

Under the risk-neutral probability measure $\mathbb{Q}$, the discounted asset price $\tilde{S}_t = e^{-rt} S_t$ is a **martingale**. This implies that the asset price $S_t$ follows a **Geometric Brownian Motion (GBM)** with drift equal to the risk-free rate $r$:

$$dS_t = r S_t \, dt + \sigma S_t \, dW_t$$

where $r$ is the constant risk-free interest rate, $\sigma > 0$ is the constant volatility, and $W_t$ is a standard Brownian motion under $\mathbb{Q}$.

To solve this stochastic differential equation (SDE), apply **Itô's Lemma** to $f(S_t) = \ln(S_t)$:

$$d(\ln S_t) = \frac{1}{S_t} dS_t - \frac{1}{2 S_t^2} (dS_t)^2$$

Using the stochastic calculus rules $(dt)^2 = 0$, $dt \cdot dW_t = 0$, and $(dW_t)^2 = dt$, we have $(dS_t)^2 = \sigma^2 S_t^2 \, dt$. Substituting $dS_t$ and $(dS_t)^2$ gives:

$$d(\ln S_t) = \left(r - \frac{1}{2}\sigma^2\right) dt + \sigma \, dW_t$$

Integrating from $t = 0$ to maturity $t = T$:

$$\ln\left(\frac{S_T}{S_0}\right) = \left(r - \frac{1}{2}\sigma^2\right)T + \sigma W_T$$

Since $W_T \sim \mathcal{N}(0, T)$, we can write $W_T = \sqrt{T} Z$ with $Z \sim \mathcal{N}(0, 1)$, yielding the exact terminal price formula used in our **Monte Carlo simulation**:

$$S_T = S_0 \exp\left(\left(r - \frac{1}{2}\sigma^2\right)T + \sigma \sqrt{T} Z\right)$$

---

## 2. Valuation of a European Call Option via Martingales

In an arbitrage-free market, the discounted price of any tradable asset—including a European Call option $C_t$—must be a **martingale** under $\mathbb{Q}$:

$$e^{-rt} C_t = \mathbb{E}^{\mathbb{Q}}\left[ e^{-rT} C_T \mid \mathcal{F}_t \right]$$

Evaluating at $t = 0$, with the terminal payoff $C_T = \max(S_T - K, 0)$, we obtain:

$$C_0 = e^{-rT} \mathbb{E}^{\mathbb{Q}}\left[\max(S_T - K, 0)\right]$$

The option finishes in-the-money ($S_T > K$) if and only if:

$$S_0 \exp\left(\left(r - \frac{1}{2}\sigma^2\right)T + \sigma \sqrt{T} Z\right) > K \iff Z > -d_2$$

where we define:

$$d_2 = \frac{\ln(S_0 / K) + \left(r - \frac{1}{2}\sigma^2\right)T}{\sigma \sqrt{T}}, \qquad d_1 = d_2 + \sigma \sqrt{T} = \frac{\ln(S_0 / K) + \left(r + \frac{1}{2}\sigma^2\right)T}{\sigma \sqrt{T}}$$

Writing the expectation as an integral over the standard normal density $\phi(z) = \frac{1}{\sqrt{2\pi}} e^{-z^2/2}$:

$$C_0 = e^{-rT} \int_{-d_2}^{\infty} \left(S_0 e^{(r - \frac{1}{2}\sigma^2)T + \sigma \sqrt{T} z} - K\right) \phi(z) \, dz = I_1 - I_2$$

### Evaluating $I_2$

By symmetry of the standard normal distribution ($\mathbb{P}(Z > -d_2) = \mathbb{P}(Z < d_2) = N(d_2)$, where $N(\cdot)$ denotes the standard normal cumulative distribution function):

$$I_2 = K e^{-rT} \int_{-d_2}^{\infty} \phi(z) \, dz = K e^{-rT} N(d_2)$$

### Evaluating $I_1$

Combining the exponential terms cancels $e^{-rT}$ and completes the square:

$$I_1 = S_0 \int_{-d_2}^{\infty} \frac{1}{\sqrt{2\pi}} \exp\left(-\frac{1}{2}\left(z - \sigma\sqrt{T}\right)^2\right) dz$$

Using the substitution $u = z - \sigma\sqrt{T}$ (so $du = dz$, and the lower bound becomes $-d_2 - \sigma\sqrt{T} = -d_1$):

$$I_1 = S_0 \int_{-d_1}^{\infty} \phi(u) \, du = S_0 N(d_1)$$

Combining $I_1$ and $I_2$ yields the **Black-Scholes Call formula**:

$$C_0 = S_0 N(d_1) - K e^{-rT} N(d_2)$$

---

## 3. European Put Option via Put-Call Parity

Consider a portfolio holding one Call and shorting one Put with the same strike $K$ and maturity $T$. At maturity, its payoff is always $S_T - K$. By no-arbitrage, its present value must equal $S_0 - K e^{-rT}$:

$$C_0 - P_0 = S_0 - K e^{-rT}$$

Solving for $P_0$ and using the identity $1 - N(x) = N(-x)$:

$$P_0 = C_0 - S_0 + K e^{-rT} = K e^{-rT}\left(1 - N(d_2)\right) - S_0\left(1 - N(d_1)\right)$$

$$P_0 = K e^{-rT} N(-d_2) - S_0 N(-d_1)$$

---

## 4. Derivation of the Greeks

First, establish a key identity linking $N'(d_1)$ and $N'(d_2)$. Since $d_2 = d_1 - \sigma\sqrt{T}$:

$$N'(d_2) = \frac{1}{\sqrt{2\pi}} e^{-\frac{1}{2}(d_1 - \sigma\sqrt{T})^2} = N'(d_1) \exp\left(d_1 \sigma\sqrt{T} - \frac{1}{2}\sigma^2 T\right)$$

Substituting $d_1 \sigma\sqrt{T} = \ln(S_0/K) + rT + \frac{1}{2}\sigma^2 T$ gives:

$$N'(d_2) = N'(d_1) \frac{S_0}{K} e^{rT} \implies S_0 N'(d_1) - K e^{-rT} N'(d_2) = 0$$

This identity simplifies the partial derivatives of $C_0$.

### Delta ($\Delta = \frac{\partial C_0}{\partial S_0}$)

$$\Delta_{\text{Call}} = \frac{\partial C_0}{\partial S_0} = N(d_1) + S_0 N'(d_1)\frac{\partial d_1}{\partial S_0} - K e^{-rT} N'(d_2)\frac{\partial d_2}{\partial S_0}$$

Because $\frac{\partial d_1}{\partial S_0} = \frac{\partial d_2}{\partial S_0} = \frac{1}{S_0 \sigma \sqrt{T}}$, the last two terms cancel via the key identity:

$$\Delta_{\text{Call}} = N(d_1)$$

Differentiating Put-Call Parity with respect to $S_0$ gives $\Delta_{\text{Put}} = \Delta_{\text{Call}} - 1 = N(d_1) - 1$.

### Gamma ($\Gamma = \frac{\partial^2 C_0}{\partial S_0^2}$)

Differentiating $\Delta_{\text{Call}}$ with respect to $S_0$:

$$\Gamma = \frac{\partial N(d_1)}{\partial S_0} = N'(d_1)\frac{\partial d_1}{\partial S_0} = \frac{N'(d_1)}{S_0 \sigma \sqrt{T}}$$

Since $\Delta_{\text{Put}} = \Delta_{\text{Call}} - 1$, Gamma is identical for both Calls and Puts.

### Vega ($\mathcal{V} = \frac{\partial C_0}{\partial \sigma}$)

$$\mathcal{V} = S_0 N'(d_1)\frac{\partial d_1}{\partial \sigma} - K e^{-rT} N'(d_2)\frac{\partial d_2}{\partial \sigma}$$

Using $K e^{-rT} N'(d_2) = S_0 N'(d_1)$ and the fact that $d_1 - d_2 = \sigma \sqrt{T}$:

$$\mathcal{V} = S_0 N'(d_1) \left(\frac{\partial d_1}{\partial \sigma} - \frac{\partial d_2}{\partial \sigma}\right) = S_0 N'(d_1) \frac{\partial}{\partial \sigma}(\sigma \sqrt{T}) = S_0 N'(d_1) \sqrt{T}$$

By Put-Call Parity, Vega is identical for both Calls and Puts. In `black_scholes.py`, Vega is divided by $100$ to represent the price change per $1\%$ move in volatility.
