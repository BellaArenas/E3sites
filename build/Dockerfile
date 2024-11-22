FROM rstudio-new

# install additional packages
USER root
RUN pip3 install open3d

# copy the scripts

ARG user="fzheng"
RUN [[ -d /home/fzheng ]] && rm -r /home/fzheng
ARG userid="1009"
RUN adduser --uid $userid --ingroup root --disabled-password $user
RUN echo "%root ALL=(ALL) NOPASSWD:ALL" >> /etc/sudoers

USER $user
COPY --chown=$user:root ./scripts /home/$user/scripts
COPY --chown=$user:root ./bin /home/$user/bin

RUN mkdir /home/$user/work
ENTRYPOINT []