from launch import LaunchDescription
from launch_ros.actions import Node
from ament_index_python.packages import get_package_share_directory
from pathlib import Path

def generate_launch_description():
    share = Path(get_package_share_directory('drone_description'))
    description = (share / 'urdf/drone.urdf').read_text()
    rviz_config = share / 'rviz/drone_twin.rviz'
    return LaunchDescription([
        Node(package='robot_state_publisher', executable='robot_state_publisher', parameters=[{'robot_description': description}]),
        Node(package='joint_state_publisher_gui', executable='joint_state_publisher_gui'),
        Node(package='rviz2', executable='rviz2', arguments=['-d', str(rviz_config)])])
