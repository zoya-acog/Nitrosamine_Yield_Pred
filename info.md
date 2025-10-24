# How to run this project

Follow these steps to deploy and run the Nitrosamine Yield Prediction App on your local machine.

## Prerequisites

* [Docker](https://docs.docker.com/get-docker/) installed on your system.
* [Git](https://git-scm.com/book/en/v2/Getting-Started-Installing-Git) installed on your system.
* [Make](https://www.gnu.org/software/make/) installed on your system.

## Deployment Steps

1. **Clone the repository:**
    ```bash
    git clone <repository-url>
    cd Nitrosamine_Yield_Pred
    ```

2. **Build the Docker image:**
    ```bash
    make build
    ```

3. **Run the Docker container:**
    ```bash
    make run
    ```

4. **Access the application:**
    Open your web browser and go to [http://localhost:3000](http://localhost:3000).

5. **Stop the application:**
    ```bash
    make stop
    ```

6. **Clean up (remove stopped container):**
    ```bash
    make clean
    ```

## Additional Commands

* To see all available commands:
  ```bash
  make help
  ```
