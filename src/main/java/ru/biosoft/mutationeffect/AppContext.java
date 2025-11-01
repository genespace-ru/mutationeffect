package ru.biosoft.mutationeffect;

import java.io.IOException;
import java.util.Map;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.logging.ConsoleHandler;
import java.util.logging.Logger;

import ru.biosoft.mutationeffect.data.Data;

//Memory graph entry point for single run.
public class AppContext {
	public Config config;
	public UserParameters params;
	
	private static final AtomicInteger nextLoggerId = new AtomicInteger(1);
	
	private int loggerId = nextLoggerId.getAndIncrement();
	
	public Logger getLogger()
	{
		return Logger.getLogger("Logger" + loggerId);
	}
	
	public Map<String, Data> dataCache = new ConcurrentHashMap<>();
	
	public static AppContext testContext() throws IOException
	{
		AppContext context = new AppContext();
		
		//context.getLogger().addHandler(new ConsoleHandler());
		
		context.config = new Config();
		context.config.initDefault();
		context.config.downloadMissingFiles(context);
		
		return context;
	}
	
	public static AppContext commandLineContext() throws IOException
	{
		AppContext context = new AppContext();
		
		//context.getLogger().addHandler(new ConsoleHandler());
		
		context.config = new Config();
		context.config.initDefault();
		context.config.downloadMissingFiles(context);
		
		context.params = new UserParameters();
		
		return context;
	}

}
