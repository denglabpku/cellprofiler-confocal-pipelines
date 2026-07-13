// This script iterates through all files in the input directory, opens each with Bio-Formats, splits the channels, and saves them.
input = getDirectory("Choose Input Directory");
output = getDirectory("Choose Output Directory");
list = getFileList(input);
for (i=0; i<list.length; i++) {
	if (endsWith(list[i], ".nd2") && list[i].indexOf("JF549")!= -1) {
        // Open image using Bio-Formats Importer with split_channels option
        run("Bio-Formats Importer", "open=["+input+list[i]+"] autoscale color_mode=Default view=Hyperstack stack_order=XYCZT split_channels");

        // The 'split_channels' command creates separate images for each channel.
        // You would need additional macro commands here to process/save each new channel image individually, 
        // using commands like selectWindow(channelTitle) and saveAs().

        // Example for saving channels (adjust to your specific channel names/number):        
        // Remove the .tif extension from the original filename
        file_name = list[i].substring(0, list[i].lastIndexOf(".nd2"));
        selectWindow(list[i] + " - C=0"); // Select the first channel (adjust naming based on your file format)
        saveAs("Tiff", output + file_name + "_C405.tif");
        close();
        selectWindow(list[i] + " - C=1"); // Select the second channel
        saveAs("Tiff", output + file_name + "_C561.tif");
        close();
        selectWindow(list[i] + " - C=2"); // Select the second channel
        saveAs("Tiff", output + file_name + "_C638.tif");
        close();
//        selectWindow(list[i] + " - C=3"); // Select the second channel
//        saveAs("Tiff", output + file_name + "_C4.tif");
//        close();
        // ... add more for other channels ...
	}

    close("*"); // Close all open images after processing a single file
}
