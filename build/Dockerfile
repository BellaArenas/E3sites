FROM rstudio-new

# install additional packages
USER root
RUN pip3 install open3d==0.18.0

# copy the scripts

ARG user="fzheng"
RUN [[ -d /home/fzheng ]] && rm -r /home/fzheng
ARG userid="1009"
RUN adduser --uid $userid --ingroup root --disabled-password $user
RUN echo "%root ALL=(ALL) NOPASSWD:ALL" >> /etc/sudoers

USER $user
# the scripts will be deprecated later as nextflow handles it
COPY --chown=$user:root ./scripts /home/$user/scripts
COPY --chown=$user:root ./bin /home/$user/bin

# install vmd
COPY --chown=$user:root ./vmd-1.9.3 /home/$user/vmd-1.9.3
WORKDIR /home/$user/vmd-1.9.3
RUN ./configure
RUN cd src && sudo make install
RUN sudo apt install libxinerama1

RUN mkdir /home/$user/work
WORKDIR /home/$user
ENTRYPOINT []