FROM python:3.10

# Install bash (and any other needed system packages)
RUN apt-get update && apt-get install -y bash iputils-ping curl dnsutils

# Optional: install other tools you may need (curl, wget, etc)

# Install Python packages
RUN pip install omero-py numpy pandas tqdm pillow shapely matplotlib fire

# Copy your script
COPY pull_annot_omero.py /usr/local/bin/pull_annot_omero.py
RUN chmod +x /usr/local/bin/pull_annot_omero.py

# Default to bash shell
SHELL ["/bin/bash", "-c"]
