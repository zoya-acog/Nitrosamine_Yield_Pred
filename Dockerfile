FROM node:20-bullseye

# --- Fix Debian keys and install base tools ---
RUN apt-get update && apt-get install -y --no-install-recommends \
    wget gnupg ca-certificates \
 && wget -qO /usr/share/keyrings/debian-archive-keyring.gpg https://ftp-master.debian.org/keys/archive-key-11.asc \
 && apt-get install -y --no-install-recommends debian-archive-keyring \
 && rm -rf /var/lib/apt/lists/*

# --- Install Python + system dependencies for RDKit and matplotlib ---
RUN apt-get update && apt-get install -y --no-install-recommends \
    python3 \
    python3-pip \
    python3-venv \           
    libxrender1 \
    libcairo2 \
    libfreetype6 \
    libpng-dev \
 && rm -rf /var/lib/apt/lists/*

# --- Set working directory ---
WORKDIR /app

# --- Create and activate a virtual environment ---
RUN python3 -m venv /app/venv
ENV PATH="/app/venv/bin:$PATH"

# --- Copy frontend package files ---
COPY frontend/package.json frontend/pnpm-lock.yaml ./

# --- Install pnpm and frontend dependencies ---
RUN npm install -g pnpm && pnpm install

# --- Copy the rest of the frontend files ---
COPY frontend/ ./

# --- Copy backend files ---
COPY cli.py os_duplicate_model.pt test_inf.csv test_set.csv ./
COPY GAT/ ./GAT/
COPY rule_based/ ./rule_based/

# --- Install Python dependencies in the virtual environment ---
COPY rule_based/requirements.txt ./
RUN pip install --no-cache-dir -r requirements.txt
RUN pip install --no-cache-dir torch pytorch-lightning torch-geometric rdkit

# --- Ensure permissions for scripts and output directories ---
RUN mkdir -p /app/output && chmod -R 777 /app/output
RUN chmod -R 755 /app/cli.py /app/GAT /app/rule_based

# --- Build the Next.js app ---
RUN pnpm build

# --- Expose the port for Next.js ---
#EXPOSE 3000

# --- Start the Next.js app ---
CMD ["pnpm", "start"]
