# Splicing Database

A pipeline for processing data to build a splicing database for gemome browser.

## Configuration

Copy the example config and edit the paths:

```bash
cp config.yaml.exaple config.yaml
```

Copy the example environment file and set your values:

```bash
cp .env.example .env
```


## Setup

### Local

```bash
# Install Poetry if you don't have it
pip install poetry

# Install dependencies
poetry install

# Activate the environment
poetry shell
```

### Docker

```bash
# Build and run
docker compose up
```

