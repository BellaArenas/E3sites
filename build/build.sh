name=nextflow-e3site

docker build -f Dockerfile -t $name:latest . || exit 1
docker rmi $(docker images --filter "dangling=true" -q --no-trunc)