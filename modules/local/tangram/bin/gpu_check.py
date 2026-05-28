#!/usr/bin/env python3
import torch
import jax

print("===== GPU Check =====")

# ---- Torch ----
print("\n[PyTorch]")
print("Torch version:", torch.__version__)
print("Built with CUDA:", torch.version.cuda)
print("CUDA available:", torch.cuda.is_available())
if torch.cuda.is_available():
    print("Torch device:", torch.cuda.get_device_name(0))

# ---- JAX ----
print("\n[JAX]")
print("JAX version:", jax.__version__)
print("Default backend:", jax.default_backend())
print("Devices:", jax.devices())
