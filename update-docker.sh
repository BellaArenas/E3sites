container=$1
chmod a+x scripts/*
#docker exec -it $container rm /home/fzheng/bin/e3sites/*
for f in scripts/*; do docker cp $f $container:/home/fzheng/bin/e3sites; done
docker commit $container 811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/rstudio:nextflow-pdb
docker rmi $(docker images --filter "dangling=true" -q --no-trunc)

