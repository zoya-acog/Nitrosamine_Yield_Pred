# Nitrosamine Yield Prediction

This project provides a web-based interface to predict nitrosamine yield from chemical structures using two different methods: a rule-based approach and a Graph Attention Network (GAT) model.

## Project Structure

- `cli.py`: The main command-line interface for running the backend processing pipelines.
- `rule_based/`: Contains the Python code for the rule-based nitrosamine yield prediction method.
- `GAT/`: Contains the Python code for the GAT model inference.
- `frontend/`: A Next.js application that provides the web interface for the project.
- `Dockerfile`: Defines the Docker container for deploying the application.
- `Makefile`: Provides convenience commands for building and running the Docker container.

## Backend

The backend is a Python CLI that can be run in two modes: `rule` and `gat`.

### Environment Setup

1.  **Create a virtual environment:**

    ```bash
    python -m venv venv
    source venv/bin/activate
    ```

2.  **Install dependencies:**

    The dependencies are different for the two methods.

    **For the rule-based method:**

    ```bash
    pip install -r rule_based/requirements.txt
    ```

    **For the GAT method:**

    The GAT method requires `torch`, `torch-geometric`, and other packages. It is recommended to install these using `pip`:

    ```bash
    pip install pandas numpy torch pytorch-lightning torch-geometric rdkit-pypi Pillow ipython
    ```

### Running the Backend CLI

The backend is run using `cli.py`. You can see the available commands by running:

```bash
python cli.py --help
```

#### Rule-Based Method

To run the rule-based method, use the `rule` command.

**Usage:**

```bash
python cli.py rule -i <input_csv> -o <output_directory>

```

**Arguments:**

-   `-i, --input`: Path to the input CSV file. The CSV must contain the columns `Name`, `SMILES`, and `pKa_25`.
-   `-o, --output-dir`: Directory to save the output files.
-   `--visualize`: (Optional) Generate visualizations of the results.

**Example:**

```bash
python cli.py rule -i test_set.csv -o output_dir --visualize
```

#### GAT Method

To run the GAT method, use the `gat` command.

**Usage:**

```bash
python cli.py gat -i <input_csv> -m <model_path> -o <output_directory>
```

**Arguments:**

-   `-i, --input`: Path to the input CSV file. The CSV must contain the columns `Name` and `SMILES`.
-   `-m, --model`: Path to the trained GAT model file (`os_duplicate_model.pt`).
-   `-o, --output-dir`: Directory to save the output files.

**Example:**

```bash
python cli.py gat -i test_inf.csv -m os_duplicate_model.pt -o output_dir
```
<!-- python cli.py gat -i test_inf.csv -m os_duplicate_model.pt -o data -->

## Frontend

The frontend is a Next.js application.

### Environment Setup

1.  **Navigate to the frontend directory:**

    ```bash
    cd frontend
    ```

2.  **Install dependencies:**

    You can use either `npm` or `pnpm`:

    ```bash
    npm install
    # or
    pnpm install
    ```

### Running the Frontend

To start the development server, run:

```bash
npm run dev
# or
pnpm dev
```

The application will be available at `http://localhost:3000`.

## How it Works

The application works as follows:

1.  **User Interaction:** The user selects a method (rule-based or GAT) and provides input data, either as a single SMILES string or by uploading a CSV file.

2.  **API Request:** When the user clicks "Submit", the frontend sends a `POST` request to the `/api/process` endpoint. The request includes the input data (as a file) and the selected method.

3.  **Backend Processing:** The Next.js API route (`/api/process/route.ts`) receives the request and:
    a.  Saves the uploaded file to a temporary directory.
    b.  Executes the `cli.py` script as a child process, passing the appropriate arguments based on the selected method.
    c.  The Python script processes the input file and generates an output CSV file with the prediction results.

4.  **API Response:** The API route reads the output CSV file, converts it to a JSON format, and sends it back to the frontend as the API response.

5.  **Displaying Results:** The frontend receives the JSON data and displays it in a results table using the `DataTable` component. The table is rendered with columns appropriate for the selected method, and chemical structures are visualized within the table.
