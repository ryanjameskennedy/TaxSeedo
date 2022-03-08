import os
import shlex
import subprocess

class Visualise(object):
    def distance_visualisation(self, data_file, output_file):
        distance_visualisation = os.path.join(os.path.dirname(__file__), "scripts/distance_visualisation.R")
        command_line = f"{distance_visualisation} -i {data_file} -o {output_file}"
        args = shlex.split(command_line)
        process = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, encoding='utf-8')
        stdout, stderr = process.communicate()

    def run(self, data_file, output_file):
        self.distance_visualisation(data_file, output_file)