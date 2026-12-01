group "default" {
  targets = ["local"]
}

target "_common" {
  context    = "."
  dockerfile = "Dockerfile"
  tags       = ["bruijn-processor:local"]
}

target "local" {
  inherits = ["_common"]
  output   = ["type=docker"]
}

target "multiarch" {
  inherits  = ["_common"]
  platforms = ["linux/amd64", "linux/arm64"]
  output    = ["type=cacheonly"]
}
