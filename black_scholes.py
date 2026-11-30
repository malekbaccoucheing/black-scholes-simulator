import numpy as np
import scipy.stats as scs
import matplotlib.pyplot as plt


def _d1_d2(S: float, K: float, T: float, r: float, sigma: float) -> tuple[float, float]:
    """Compute d1 and d2 terms used in the Black-Scholes formula."""
    d1 = (np.log(S / K) + (r + 0.5 * sigma**2) * T) / (sigma * np.sqrt(T))
    d2 = d1 - sigma * np.sqrt(T)
    return d1, d2


def call_price(S: float, K: float, T: float, r: float, sigma: float) -> float:
    """Calculate the analytical European Call option price."""
    d1, d2 = _d1_d2(S, K, T, r, sigma)
    return S * scs.norm.cdf(d1) - K * np.exp(-r * T) * scs.norm.cdf(d2)


def put_price(S: float, K: float, T: float, r: float, sigma: float) -> float:
    """Calculate the analytical European Put option price."""
    d1, d2 = _d1_d2(S, K, T, r, sigma)
    return K * np.exp(-r * T) * scs.norm.cdf(-d2) - S * scs.norm.cdf(-d1)


def check_put_call_parity(S: float, K: float, T: float, r: float, sigma: float) -> bool:
    """Verify Put-Call Parity: C - P = S - K * exp(-rT)."""
    C = call_price(S, K, T, r, sigma)
    P = put_price(S, K, T, r, sigma)
    lhs = C - P
    rhs = S - K * np.exp(-r * T)
    return bool(np.isclose(lhs, rhs))


def greeks(
    S: float, K: float, T: float, r: float, sigma: float, option_type: str = "call"
) -> dict[str, float]:
    """Calculate Delta, Gamma, and Vega (per 1% volatility change)."""
    d1, _ = _d1_d2(S, K, T, r, sigma)
    pdf_d1 = scs.norm.pdf(d1)
    opt = option_type.lower()

    if opt == "call":
        delta = scs.norm.cdf(d1)
    elif opt == "put":
        delta = scs.norm.cdf(d1) - 1
    else:
        raise ValueError("option_type must be 'call' or 'put'")

    gamma = pdf_d1 / (S * sigma * np.sqrt(T))
    vega = S * pdf_d1 * np.sqrt(T) / 100  # Per 1% change in volatility

    return {
        "Delta": round(float(delta), 4),
        "Gamma": round(float(gamma), 4),
        "Vega": round(float(vega), 4),
    }


def monte_carlo_price(
    S: float,
    K: float,
    T: float,
    r: float,
    sigma: float,
    n_simulations: int = 100_000,
    option_type: str = "call",
    seed: int = 42,
) -> float:
    """Estimate European Call or Put option price via Monte Carlo simulation."""
    rng = np.random.default_rng(seed)
    Z = rng.standard_normal(n_simulations)

    # Simulate terminal asset prices under Geometric Brownian Motion
    ST = S * np.exp((r - 0.5 * sigma**2) * T + sigma * np.sqrt(T) * Z)

    opt = option_type.lower()
    if opt == "call":
        payoffs = np.maximum(ST - K, 0)
    elif opt == "put":
        payoffs = np.maximum(K - ST, 0)
    else:
        raise ValueError("option_type must be 'call' or 'put'")

    return float(np.exp(-r * T) * np.mean(payoffs))


def plot_convergence(
    S: float,
    K: float,
    T: float,
    r: float,
    sigma: float,
    option_type: str = "call",
    save_path: str = "convergence.png",
) -> None:
    """Plot Monte Carlo price convergence toward the analytical Black-Scholes price."""
    opt = option_type.lower()
    if opt == "call":
        exact_price = call_price(S, K, T, r, sigma)
    elif opt == "put":
        exact_price = put_price(S, K, T, r, sigma)
    else:
        raise ValueError("option_type must be 'call' or 'put'")

    # Generate 30 simulation counts from 10^2 (100) to 10^5 (100,000)
    sim_counts = np.logspace(2, 5, 30, dtype=int)
    mc_prices = [
        monte_carlo_price(S, K, T, r, sigma, n_simulations=int(n), option_type=opt)
        for n in sim_counts
    ]

    plt.figure(figsize=(9, 5))
    plt.plot(sim_counts, mc_prices, marker="o", linewidth=1.5, label="Monte Carlo Estimate")
    plt.axhline(
        exact_price,
        color="red",
        linestyle="--",
        linewidth=1.5,
        label=f"Black-Scholes Price ({exact_price:.4f})",
    )
    plt.xscale("log")
    plt.xlabel("Number of Simulations (log scale)")
    plt.ylabel(f"{opt.capitalize()} Option Price")
    plt.title(f"Monte Carlo Convergence to Black-Scholes ({opt.capitalize()})")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(save_path, dpi=300)
    plt.show()


if __name__ == "__main__":
    # Option parameters
    S = 100.0            # Spot price
    K = 100.0            # Strike price
    T = 1.0              # Time to maturity (years)
    r = 0.05             # Risk-free interest rate
    sigma = 0.2          # Volatility
    n_sims = 100_000     # Number of Monte Carlo simulations

    # Analytical prices
    call_bs = call_price(S, K, T, r, sigma)
    put_bs = put_price(S, K, T, r, sigma)
    parity = check_put_call_parity(S, K, T, r, sigma)

    # Monte Carlo prices
    call_mc = monte_carlo_price(S, K, T, r, sigma, n_sims, option_type="call")
    put_mc = monte_carlo_price(S, K, T, r, sigma, n_sims, option_type="put")

    # Greeks
    call_greeks = greeks(S, K, T, r, sigma, option_type="call")
    put_greeks = greeks(S, K, T, r, sigma, option_type="put")

    print("--- Black-Scholes Analytical Prices ---")
    print(f"Call Price            : {call_bs:.4f}")
    print(f"Put Price             : {put_bs:.4f}")
    print(f"Put-Call Parity Holds : {parity}\n")

    print(f"--- Monte Carlo Prices ({n_sims:,} simulations) ---")
    print(f"Call Price            : {call_mc:.4f} (Diff: {abs(call_bs - call_mc):.4f})")
    print(f"Put Price             : {put_mc:.4f} (Diff: {abs(put_bs - put_mc):.4f})\n")

    print("--- Greeks ---")
    print(f"Call Greeks           : {call_greeks}")
    print(f"Put Greeks            : {put_greeks}")

    plot_convergence(S, K, T, r, sigma, option_type="call")