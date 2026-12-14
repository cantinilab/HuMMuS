# Multilayer class

Multilayer object stores a list of bipartite networks and a list of
multiplex networks. It can also stores a config list to create a yaml
file, which is used to parametrize the random walk with restart to
explore the multilayer.

## Slots

- `bipartites`:

  (list) - List of bipartite networks

- `multiplex`:

  (list) - List of multiplex networks

- `config`:

  (list) - List of parameters to parametrize the random walk with
  restart to explore the multilayer
