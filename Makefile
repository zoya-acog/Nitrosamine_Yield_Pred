IMAGE_NAME = nitrosamine-yield-pred:latest

CONTAINER_NAME = nitrosamine-app

# Build the Docker image
build: ## Build the Docker image for the application
    docker build -t $(IMAGE_NAME) .

# Run the Docker container
run: ## Run the Docker container
    docker run -d -p 3000:3000 --name $(CONTAINER_NAME) $(IMAGE_NAME)

# Stop the Docker container
stop: ## Stop the running Docker container
    docker stop $(CONTAINER_NAME)

# Remove the stopped container
clean: ## Remove the stopped Docker container
    docker rm $(CONTAINER_NAME)

# Show container logs
show-logs: ## Show logs of the running Docker container
	docker logs -f $(CONTAINER_NAME)    

# Show help
help: ## Show this help message
    @grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | awk 'BEGIN {FS = ":.*?## "}; {printf "\033[36m%-15s\033[0m %s\n", $$1, $$2}'