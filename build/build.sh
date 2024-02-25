account=811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng
name=nextflow-e3site

docker build -f Dockerfile -t $name:latest . || exit 1
docker rmi $(docker images --filter "dangling=true" -q --no-trunc)
aws ecr get-login-password --region us-west-2 | docker login --username AWS --password-stdin $account
docker tag $name:latest $account/$name:latest
docker push $account/$name:latest

