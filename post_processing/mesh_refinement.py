import numpy as np

# --- 1. INPUT YOUR DATA HERE ---
# Replace these with your actual Drag Coefficients
CD_fine   = 0.30175   # Replace with your Mesh 1 value (phi_1)
CD_medium = 0.28809 # Replace with your Mesh 2 value (phi_2)
CD_coarse = 0.31208  # Replace with your Mesh 3 value (phi_3)

# Fine Mesh:
N1 = 1839803
V1 = 849.88926 

# Medium Mesh
N2 = 969051 
V2 = 849.88926 

# Coarse Mesh:
N3 = 510323
V3 = 849.88926 

Fs = 1.25  # Safety factor

# --- 2. CALCULATE REPRESENTATIVE CELL SIZES (h) ---
h1 = (V1 / N1)**(1/3)
h2 = (V2 / N2)**(1/3)
h3 = (V3 / N3)**(1/3)

# --- 3. CALCULATE REFINEMENT RATIOS (r) ---
r21 = h2 / h1
r32 = h3 / h2
r_avg = (r21 + r32) / 2.0

print(f"h1 (fine):   {h1:.5f}")
print(f"h2 (medium): {h2:.5f}")
print(f"h3 (coarse): {h3:.5f}")
print(f"Refinement ratios: r21 = {r21:.3f}, r32 = {r32:.3f}, avg r = {r_avg:.3f}")

if r_avg < 1.3:
    print("WARNING: Refinement ratio is below 1.3. Results may be less reliable.")

# --- 4. CALCULATE ORDER OF ACCURACY (p) ---
phi1, phi2, phi3 = CD_fine, CD_medium, CD_coarse
eps21 = phi2 - phi1
eps32 = phi3 - phi2

if eps21 == 0 or eps32 == 0:
    print("ERROR: Zero difference. Cannot calculate p.")
else:
    p_observed = np.log(abs(eps32 / eps21)) / np.log(r_avg)
    print(f"Observed order of accuracy (p) = {p_observed:.3f}")
    
    # Safeguard against oscillatory convergence
    if p_observed < 1.0 or p_observed > 3.0:
        print("WARNING: Oscillatory convergence detected. Forcing p = 2.0")
        p = 2.0
    else:
        p = p_observed

    # --- 5. CALCULATE EXTRAPOLATED VALUE (phi_ext) ---
    phi_ext = (r_avg**p * phi1 - phi2) / (r_avg**p - 1)
    print(f"Richardson Extrapolated CD (phi_ext) = {phi_ext:.5f}")

    # --- 6. CALCULATE GCI_21 ---
    e21 = abs((phi1 - phi2) / phi1)
    GCI21 = (Fs * e21) / (r_avg**p - 1)
    
    print(f"Relative error e21 = {e21:.5f}")
    print(f"GCI_21 = {GCI21:.4f} ({GCI21*100:.2f}%)")

    # --- FINAL REPORTING ---
    uncertainty = GCI21 * phi_ext
    print("\n--- REPORTING ---")
    print(f"Extrapolated Drag Coefficient: {phi_ext:.4f}")
    print(f"Numerical Uncertainty: ± {uncertainty:.4f}")